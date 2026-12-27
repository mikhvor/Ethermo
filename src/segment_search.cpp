#include "segment_search.hpp"
#include "calculation_budget.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
struct PlanningLimit : std::runtime_error { using std::runtime_error::runtime_error; };

struct Ledger {
    const SegmentPlannerLimits& limits;
    std::size_t refs{},bytes{};
    void add(std::size_t references,std::size_t estimated_bytes) {
        if(references>limits.max_total_references-refs || estimated_bytes>limits.max_estimated_bytes-bytes)
            throw PlanningLimit("Segment planning structural budget exceeded; no plan produced");
        refs+=references;bytes+=estimated_bytes;
    }
    void text(const std::string& value) {
        // Two copies cover string/vector growth while constructing the plan.
        if(value.size()>limits.max_estimated_bytes/2)throw PlanningLimit("Segment planning metadata budget exceeded; no plan produced");
        add(0,2*value.size());
    }
    template<class T> void node() {
        // Conservative accounting for a tree node and vector growth; exact
        // allocator overhead is platform dependent and needs a worker cap.
        add(1,2*(sizeof(T)+4*sizeof(void*)));
    }
};
void checkpoint(const CalculationBudget* budget) {if(budget)budget->checkpoint();}

bool covers(const std::vector<std::array<double,2>>& ranges,double lo,double hi) {
    double covered=lo;bool started=false;
    for(const auto& range:ranges) {
        if(range[1]<covered)continue;
        if(range[0]>covered)break;
        started=true;covered=std::max(covered,range[1]);
        if(covered>=hi)return true;
    }
    return started && covered>=hi;
}
bool compatible(const Species& species,const ElementVector& remaining) {
    for(std::size_t i=0;i<element_count;++i)if(species.atoms[i]>0 && remaining[i]==0)return false;
    return true;
}
void check_species(const Species& species,const SegmentPlannerLimits& limits,const CalculationBudget* budget) {
    bool atoms=false;
    for(double value:species.atoms) {
        if(!std::isfinite(value)||value<0)throw std::runtime_error("Invalid segment species composition: "+species.name);
        atoms|=value>0;
    }
    const bool electron=species.name=="e-" && species.charge==-1 && !species.condensed && !atoms;
    if((!atoms && !electron) || (species.name=="e-" && !electron))throw std::runtime_error("Invalid segment species composition: "+species.name);
    if(species.charge && species.condensed)throw std::runtime_error("Charged condensed phases are unsupported: "+species.name);
    if(species.intervals.size()>limits.max_intervals_per_species)throw PlanningLimit("Segment planning interval-per-species limit exceeded; no plan produced");
    for(const auto& interval:species.intervals) {
        checkpoint(budget);
        if(!std::isfinite(interval.minimum_K)||!std::isfinite(interval.maximum_K)||interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K)
            throw std::runtime_error("Invalid segment species interval: "+species.name);
    }
}

SegmentSpeciesInfo describe(const Species& s,bool fixed,double fixed_moles,Ledger& ledger,const CalculationBudget* budget) {
    ledger.add(1,2*sizeof(SegmentSpeciesInfo));ledger.text(s.name);
    SegmentSpeciesInfo result{s.name,s.condensed,s.charge,fixed,fixed_moles,{}};
    for(const auto& interval:s.intervals) {
        checkpoint(budget);
        ledger.add(1,2*sizeof(std::array<double,2>));
        result.intervals_K.push_back({interval.minimum_K,interval.maximum_K});
    }
    std::sort(result.intervals_K.begin(),result.intervals_K.end(),[](const auto& a,const auto& b){return a[0]<b[0] || (a[0]==b[0] && a[1]<b[1]);});
    return result;
}

SegmentCoverage classify(const SegmentPointPlan& point,double lo,double hi,
                         const std::vector<std::pair<std::string,double>>& coverage_fixed,
                         const std::vector<Species>& data,Ledger& ledger,const CalculationBudget* budget) {
    SegmentCoverage out;
    std::vector<std::string> ion_names;
    struct Choice { std::size_t primary{},selected{},count{}; };
    std::vector<Choice> choices(point.input.fixed_condensates.empty()?0:point.input.fixed_species.size());
    for(std::size_t i=0;i<point.species.size();++i) {
        checkpoint(budget);
        const auto& item=point.species[i];const bool available=covers(item.intervals_K,lo,hi);
        if(item.fixed && !choices.empty()) {
            auto& choice=choices[item.fixed_index];
            if(item.name==point.input.fixed_species[item.fixed_index].first)choice.primary=i;
            if(available){choice.selected=i;++choice.count;}
        } else {
            auto& dst=item.fixed?(available?out.fixed_available:out.fixed_unavailable)
                                :(available?out.free_available:out.free_unavailable);
            ledger.add(1,2*sizeof(std::size_t));dst.push_back(i);
        }
        if(available && point.input.ionized && (!item.fixed || item.fixed_moles>0)) {
            ledger.add(1,2*sizeof(std::string));ledger.text(item.name);ion_names.push_back(item.name);
        }
    }
    for(const auto& choice:choices) {
        checkpoint(budget);
        ledger.add(1,2*sizeof(std::size_t));
        if(choice.count==1)out.fixed_available.push_back(choice.selected);
        else {
            out.fixed_unavailable.push_back(choice.primary);
            if(out.reason.empty())out.reason=std::string(choice.count?"FIX phase is ambiguous: ":"FIX data unavailable: ")+point.species[choice.primary].name;
        }
    }
    out.fully_fixed=!point.input.fixed_species.empty() &&
        std::none_of(point.remaining_moles.begin(),point.remaining_moles.end(),[](double n){return n>0;});
    if(!out.fixed_unavailable.empty()) {
        if(out.reason.empty())out.reason="Fixed species data unavailable for this interval";
    }
    else if(out.free_available.empty() && !out.fully_fixed)out.reason="No compatible free species have data for this interval";
    else if(point.input.ionized) {
        try {
            const bool automatic=!point.input.manual_candidates;
            validate_ion_candidates(point.remaining_moles,lo,ion_names,data,automatic,point.input.excluded_species,budget,coverage_fixed);
            if(hi!=lo)validate_ion_candidates(point.remaining_moles,hi,ion_names,data,automatic,point.input.excluded_species,budget,coverage_fixed);
            if(automatic)validate_automatic_neutral_coverage(point.remaining_moles,ion_names,data,point.input.excluded_species,coverage_fixed,budget);
            checkpoint(budget);
        } catch(const CalculationCancelled&) {throw;}
          catch(const IonCoverageError& e) {out.reason=e.what();out.missing_ion_coverage=true;}
          catch(const std::runtime_error& e) {out.reason=e.what();}
    }
    if(out.reason.empty())out.reason="No calculation performed; roots and stability are unverified";
    ledger.text(out.reason);
    return out;
}

void plan_point(SegmentPointPlan& out,double lo,double hi,const std::vector<Species>& data,
                const std::map<std::string,const Species*>& catalog,const SegmentPlannerLimits& limits,
                Ledger& ledger,const CalculationBudget* budget) {
    const auto& point=out.input;
    if(!point.input_error.empty())throw std::runtime_error(point.input_error);
    if(point.temperature_range_K) {
        const auto [lower,upper]=*point.temperature_range_K;
        if(!(lo<=lower && lower<upper && upper<=hi))
            throw std::runtime_error("Invalid segment point temperature range");
        lo=lower;
        hi=upper;
    }
    if((point.mode==SegmentMode::hp||point.mode==SegmentMode::uv) && !std::isfinite(point.target_energy_J))throw std::runtime_error("Invalid segment target energy");
    if((point.mode==SegmentMode::ps||point.mode==SegmentMode::vs) && !std::isfinite(point.target_entropy_J_per_K))throw std::runtime_error("Invalid segment target entropy");
    if(point.mode==SegmentMode::hp || point.mode==SegmentMode::ps) {
        if(!std::isfinite(point.pressure_Pa)||point.pressure_Pa<=0)throw std::runtime_error("Invalid segment HP pressure");
    } else if(point.mode==SegmentMode::uv || point.mode==SegmentMode::vs) {
        if(!std::isfinite(point.volume_m3)||point.volume_m3<=0)throw std::runtime_error("Invalid segment UV volume");
    } else throw std::runtime_error("Invalid segment mode");
    std::set<std::string> coordinate_names;
    for(const auto& c:point.coordinates) {
        checkpoint(budget);ledger.node<std::string>();ledger.text(c.first);
        if(c.first.empty() || !std::isfinite(c.second) || !coordinate_names.insert(c.first).second)
            throw std::runtime_error("Invalid segment point coordinates");
    }
    out.remaining_moles=point.element_moles;
    // Apply the free-element floor after subtracting FIX, as in the solver.
    for(double n:out.remaining_moles)if(!std::isfinite(n) || n<0 || (point.fixed_species.empty() && n>0 && n<1e-12))
        throw std::runtime_error("Invalid segment element inventory");
    std::set<std::string> excluded;
    std::map<std::string,std::size_t> fixed_indices;
    for(const auto& name:point.excluded_species) {
        checkpoint(budget);ledger.node<std::string>();ledger.text(name);
        if(!catalog.count(name) || !excluded.insert(name).second)throw std::runtime_error("Invalid or duplicate segment DEL: "+name);
    }
    ElementVector used{};
    std::size_t groups=0;
    for(std::size_t index=0;index<point.fixed_species.size();++index) {
        const auto& item=point.fixed_species[index];
        checkpoint(budget);
        ledger.node<decltype(fixed_indices)::value_type>();ledger.text(item.first);
        const auto found=catalog.find(item.first);
        if(found==catalog.end() || excluded.count(item.first) || !fixed_indices.emplace(item.first,index).second)
            throw std::runtime_error("Invalid, excluded or duplicate segment FIX: "+item.first);
        if(!std::isfinite(item.second)||item.second<0 || (item.second>0 && item.second<std::numeric_limits<double>::min()))throw std::runtime_error("Invalid segment FIX amount: "+item.first);
        const auto& species=*found->second;check_species(species,limits,budget);
        if(species.synthetic)throw std::runtime_error("Segment FIX requires NASA9 data: "+item.first);
        if(species.charge && !point.ionized)throw std::runtime_error("Charged segment FIX requires ions: "+item.first);
        if(species.condensed && (point.mode==SegmentMode::uv || point.mode==SegmentMode::vs) &&
           (!point.allow_fixed_condensate_volume || (point.mode==SegmentMode::vs && !point.allow_condensed_entropy)))
            throw std::runtime_error("Volume FIX requires gas species: "+item.first);
        if(const auto group=point.fixed_condensates.find(item.first);group!=point.fixed_condensates.end()) {
            ++groups;
            const auto& phases=group->second;
            if(!species.condensed || phases.empty() || phases.front()!=item.first)
                throw std::runtime_error("Invalid segment FIX phase group: "+item.first);
            for(std::size_t j=1;j<phases.size();++j) {
                checkpoint(budget);
                const auto& name=phases[j];
                const auto phase=catalog.find(name);
                ledger.node<decltype(fixed_indices)::value_type>();ledger.text(name);
                if(phase==catalog.end() || excluded.count(name) || !fixed_indices.emplace(name,index).second ||
                   phase->second->synthetic || !phase->second->condensed || phase->second->charge ||
                   phase->second->atoms!=species.atoms)
                    throw std::runtime_error("Invalid, excluded or duplicate segment FIX phase: "+name);
            }
        }
        for(std::size_t i=0;i<element_count;++i) {
            const double n=species.atoms[i]*item.second,sum=used[i]+n;
            if(!std::isfinite(n)||!std::isfinite(sum) || (species.atoms[i]>0 && item.second>0 && n==0) ||
               (used[i]>0 && n>0 && (sum==used[i]||sum==n)))throw std::runtime_error("Segment FIX balance is unrepresentable");
            used[i]=sum;
        }
    }
    if(groups!=point.fixed_condensates.size())throw std::runtime_error("Missing segment FIX amount for phase group");
    bool any_remaining=false;
    for(std::size_t i=0;i<element_count;++i) {
        const double before=out.remaining_moles[i];if(used[i]>before)throw std::runtime_error("Segment FIX exceeds element balance");
        out.remaining_moles[i]=before-used[i];
        if(used[i]>0 && out.remaining_moles[i]==before)throw std::runtime_error("Segment FIX remainder is unrepresentable");
        if(out.remaining_moles[i]>0 && out.remaining_moles[i]<1e-12)throw std::runtime_error("Invalid residual segment element inventory");
        any_remaining|=out.remaining_moles[i]>0;
    }
    if(!any_remaining && std::none_of(point.fixed_species.begin(),point.fixed_species.end(),[&](const auto& f){
        return f.second>0 && !catalog.at(f.first)->condensed && f.first!="e-";
    }))throw std::runtime_error("Fully specified FIX requires a positive gas amount");
    // The neutral-carrier check must exclude all alternatives, including
    // phases that are outside their temperature range at this probe.
    std::vector<std::pair<std::string,double>> all_fixed;
    for(const auto& s:data) {
        checkpoint(budget);
        const auto fixed=fixed_indices.find(s.name);
        const bool is_fixed=fixed!=fixed_indices.end();
        if(excluded.count(s.name) || (!is_fixed && (s.synthetic || (!point.ionized && s.charge) || !compatible(s,out.remaining_moles))))continue;
        check_species(s,limits,budget);
        if(out.species.size()>=limits.max_species_per_point)throw PlanningLimit("Segment planning species limit exceeded; no plan produced");
        const double amount=is_fixed?point.fixed_species[fixed->second].second:0;
        out.species.push_back(describe(s,is_fixed,amount,ledger,budget));
        if(is_fixed) {
            out.species.back().fixed_index=fixed->second;
            if(groups && point.ionized && !point.manual_candidates) {
                ledger.add(1,2*sizeof(all_fixed.front()));ledger.text(s.name);
                all_fixed.emplace_back(s.name,amount);
            }
        }
    }
    const auto& coverage_fixed=all_fixed.empty()?point.fixed_species:all_fixed;
    ledger.node<double>();ledger.node<double>();std::set<double> edges{lo,hi};
    const auto add_edge=[&](double t) {
        checkpoint(budget);
        if(!std::isfinite(t) || t<=0)throw std::runtime_error("Invalid segment temperature boundary");
        if(t>lo && t<hi && !edges.count(t)){ledger.node<double>();edges.insert(t);}
        if(edges.size()-1>limits.max_segments_per_point)throw PlanningLimit("Segment planning interval limit exceeded; no plan produced");
    };
    for(double t:point.additional_boundaries_K)add_edge(t);
    for(const auto& s:out.species) {
        for(const auto& interval:s.intervals_K) {
            add_edge(interval[0]);
            add_edge(interval[1]);
        }
        // Extra cuts are changes in the active BAS model, not table
        // endpoints. An excluded phase or a user fit creates no such cut.
        const auto& row=*catalog.at(s.name);
        if(row.astra_transition_fits)
            for(double edge:astra_transition_boundaries(row))add_edge(edge);
    }
    if(point.mode==SegmentMode::ps || point.mode==SegmentMode::vs) {
        // Both interior endpoints of a short upper fit can meet the
        // entropy tolerance. If neither boundary samples that same
        // mixture, verify the first interior temperature separately.
        const auto changes_fit=[&](double edge,double inside) {
            return std::any_of(out.species.begin(),out.species.end(),[&](const auto& item){
                checkpoint(budget);
                const auto& species=*catalog.at(item.name);
                return thermo_interval_at(species,edge)!=thermo_interval_at(species,inside);
            });
        };
        for(const auto& item:out.species) {
            const auto& row=*catalog.at(item.name);
            if(!row.astra_transition_fits)continue;
            for(auto left=edges.begin(),right=std::next(left);right!=edges.end();left=right,++right) {
                checkpoint(budget);
                const double first=std::nextafter(*left,*right);
                if(first>=*right)continue;
                const auto limit=astra_upper_fit_limit(row,first);
                if(limit && changes_fit(*left,first) &&
                   (*right>=*limit || changes_fit(*right,std::nextafter(*right,*left))))add_edge(first);
            }
        }
    }
    for(double edge:edges) {
        checkpoint(budget);ledger.add(1,2*sizeof(TemperatureBoundary));
        out.boundaries.push_back({edge,classify(out,edge,edge,coverage_fixed,data,ledger,budget)});
    }
    for(auto first=edges.begin(),second=std::next(first);second!=edges.end();++first,++second) {
        checkpoint(budget);ledger.add(1,2*sizeof(TemperatureSegment));TemperatureSegment segment{};
        segment.lower_K=*first;segment.upper_K=*second;
        segment.first_interior_K=std::nextafter(*first,std::numeric_limits<double>::infinity());
        segment.last_interior_K=std::nextafter(*second,-std::numeric_limits<double>::infinity());
        segment.has_search_interval=segment.first_interior_K<segment.last_interior_K;
        if(segment.has_search_interval)segment.coverage=classify(out,segment.first_interior_K,segment.last_interior_K,coverage_fixed,data,ledger,budget);
        else {segment.coverage.reason="Fewer than two representable interior temperatures; no search performed";ledger.text(segment.coverage.reason);}
        out.segments.push_back(std::move(segment));
    }
}
} // namespace

SegmentPlan plan_temperature_segments(const std::vector<SegmentPointInput>& points,double minimum_K,double maximum_K,
                                      const std::vector<Species>& data,const SegmentPlannerLimits& limits,
                                      const CalculationBudget* budget) {
    checkpoint(budget);
    if(!std::isfinite(minimum_K)||!std::isfinite(maximum_K)||minimum_K<=0||maximum_K<=minimum_K)
        throw std::runtime_error("Invalid segment search temperature range");
    if(!limits.max_points || !limits.max_species_per_point || !limits.max_segments_per_point ||
       !limits.max_total_references || !limits.max_estimated_bytes || !limits.max_catalog_species || !limits.max_intervals_per_species)
        throw std::runtime_error("Invalid segment planner limits");
    if(points.empty() || points.size()>limits.max_points || data.size()>limits.max_catalog_species)
        throw PlanningLimit("Segment planner input limit exceeded; no plan produced");
    Ledger ledger{limits};std::map<std::string,const Species*> catalog;
    for(const auto& s:data) {
        checkpoint(budget);ledger.node<std::pair<const std::string,const Species*>>();ledger.text(s.name);
        if(s.name.empty() || !catalog.emplace(s.name,&s).second)throw std::runtime_error("Invalid or duplicate segment catalog name");
    }
    SegmentPlan result{minimum_K,maximum_K,{}};std::set<std::size_t> indices;
    for(const auto& input:points) {
        checkpoint(budget);
        ledger.node<std::size_t>();
        if(!indices.insert(input.index).second)throw std::runtime_error("Duplicate segment point index");
        ledger.add(1,2*sizeof(SegmentPointPlan));
        for(const auto& c:input.coordinates){ledger.add(1,2*sizeof(c));ledger.text(c.first);}
        for(const auto& f:input.fixed_species){ledger.add(1,2*sizeof(f));ledger.text(f.first);}
        for(const auto& group:input.fixed_condensates) {
            checkpoint(budget);ledger.node<decltype(input.fixed_condensates)::value_type>();ledger.text(group.first);
            for(const auto& name:group.second){checkpoint(budget);ledger.add(1,2*sizeof(name));ledger.text(name);}
        }
        for(const auto& x:input.excluded_species){ledger.add(1,2*sizeof(x));ledger.text(x);}
        const auto boundary_count=input.additional_boundaries_K.size();
        if(boundary_count>limits.max_estimated_bytes/(2*sizeof(double)))
            throw PlanningLimit("Segment planning boundary budget exceeded; no plan produced");
        ledger.add(boundary_count,2*sizeof(double)*boundary_count);
        ledger.text(input.input_error);
        SegmentPointPlan point{};point.input=input;
        try {plan_point(point,minimum_K,maximum_K,data,catalog,limits,ledger,budget);}
        catch(const PlanningLimit&){throw;}
        catch(const CalculationCancelled&){throw;}
        catch(const std::runtime_error& e){point.species.clear();point.segments.clear();point.boundaries.clear();point.error=e.what();ledger.text(point.error);}
        result.points.push_back(std::move(point));
    }
    return result;
}
}
