#include "shock_segment_search.hpp"
#include "dos_parser.hpp"
#include "flow_fixed.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>
#include <set>
#include <stdexcept>
#include <utility>

namespace ethermo {
namespace {
// Keep the fixed rows in the temperature plan, even when they exhaust
// an element. Their fits limit the search but cannot be free candidates.
struct ShockFeed {
    ElementVector free;
    std::vector<std::string> excluded;
};
ShockFeed shock_feed(const ShockRequest& input,const std::vector<std::string>& exclusions,
                     const std::vector<Species>& catalog,const CalculationBudget& budget) {
    ShockFeed feed{input.element_moles,exclusions};
    if(input.fixed_species.empty())return feed;
    budget.checkpoint();
    feed.free=dos_fixed_inventory(input.element_moles,input.fixed_species,catalog).free;
    for(const auto& row:catalog) {
        budget.checkpoint();
        if(detail::is_fixed_gas(input.fixed_species,row.name)) {
            if(std::find(exclusions.begin(),exclusions.end(),row.name)!=exclusions.end())
                throw std::runtime_error("Shock: FIX and DEL refer to "+row.name);
        } else if(!dos_species_compatible(row.atoms,feed.free) && dos_species_compatible(row.atoms,input.element_moles) &&
                  std::find(exclusions.begin(),exclusions.end(),row.name)==exclusions.end())
            feed.excluded.push_back(row.name);
    }
    return feed;
}
std::string required_gas_error(const ShockRequest& input,const std::string& name) {
    if(detail::is_fixed_gas(input.fixed_species,name))return "Shock: нет данных для газа FIX="+name;
    return "В таблице Inbibl/Incomp нет данных для "+name;
}
// An Incomp base can contain several phases with disjoint intervals.
// Keep their coverage in the diagnostics without requiring all phases at once.
const ShockTemperatureSpecies* missing_required_gas(const ShockRequest& input,
        const ShockTemperaturePlan& plan,const ShockTemperatureCoverage& coverage) {
    for(auto k:coverage.unavailable) {
        const auto& row=plan.species.at(k);
        if(!row.condensed && (input.require_complete_gases || detail::is_fixed_gas(input.fixed_species,row.name)))return &row;
    }
    return nullptr;
}

// A temperature gap is known before any pressure trial. Do not classify a
// permanently missing carrier, numerical failure or balance error as a gap.
std::string missing_carriers(const ElementVector& feed,const detail::FixedGases& fixed,const ShockTemperaturePlan& plan,
                             const ShockTemperatureCoverage& coverage,bool allow_condensed) {
    if(coverage.unavailable.empty())return {};
    std::bitset<element_count> missing,elsewhere;
    for(std::size_t e=0;e<element_count;++e)if(feed[e]>0)missing.set(e);
    for(auto k:coverage.available) {
        const auto& row=plan.species.at(k);
        if((allow_condensed || !row.condensed) && !detail::is_fixed_gas(fixed,row.name))missing &= ~row.elements;
    }
    if(missing.none())return {};
    for(auto k:coverage.unavailable) {
        const auto& row=plan.species.at(k);
        if(!row.synthetic && (allow_condensed || !row.condensed))elsewhere |= row.elements;
    }
    if((missing & elsewhere)!=missing)return {};
    std::string message="В этом интервале нет веществ с данными для";
    for(std::size_t e=0;e<element_count;++e)
        if(missing.test(e))message+=" "+std::string(element_symbols[e]);
    return message;
}
}

ShockPSSearch search_shock_ps(const ShockRequest& input, bool extend_if_missing,
    const std::vector<std::string>& exclusions, const std::vector<Species>& catalog,
    const CalculationBudget& budget, std::optional<std::array<double,2>> extension_bounds) {
    if(!input.candidates.empty() || (input.budget && input.budget!=&budget))
        throw std::runtime_error("Shock PS search requires automatic selection and a shared budget");
    if(extension_bounds && (!(extension_bounds->at(0)>0) || !std::isfinite(extension_bounds->at(1)) ||
       extension_bounds->at(0)>input.minimum_K || extension_bounds->at(1)<input.maximum_K))
        throw std::runtime_error("Shock PS requested interval exceeds model limits");
    ShockPSSearch out;
    const auto feed=shock_feed(input,exclusions,catalog,budget);
    const auto plan_for=[&](double lo,double hi) {
        return plan_shock_temperature_segments(input.element_moles,input.ionized,
                                               feed.excluded,lo,hi,catalog,{},&budget);
    };
    const auto main=plan_for(input.minimum_K,input.maximum_K);
    auto evaluate=[&](const ShockTemperaturePlan& plan,const ShockTemperatureCoverage& coverage,
                      double lo,double hi) {
        budget.checkpoint();
        if(const auto* gas=missing_required_gas(input,plan,coverage))
            throw std::runtime_error(required_gas_error(input,gas->name));
        if(auto gap=missing_carriers(feed.free,input.fixed_species,plan,coverage,true);!gap.empty())
            throw std::runtime_error(gap);
        auto q=input;
        q.minimum_K=lo;q.maximum_K=hi;q.budget=&budget;
        q.check_boundary=lo==hi;
        q.allow_expansion_state=true;
        bool gas=false;
        for(auto index:coverage.available) {
            const auto& row=plan.species.at(index);
            if(row.condensed)q.allow_condensed=true;
            else gas=true;
            if(!detail::is_fixed_gas(q.fixed_species,row.name))q.candidates.push_back(row.name);
        }
        if(!gas)throw std::runtime_error("Нет доступных газов");
        if(q.ionized) {
            validate_ion_candidates(feed.free,lo,q.candidates,catalog,true,exclusions,&budget,q.fixed_species);
            if(hi!=lo)validate_ion_candidates(feed.free,hi,q.candidates,catalog,true,exclusions,&budget,q.fixed_species);
            validate_automatic_neutral_coverage(feed.free,q.candidates,catalog,exclusions,q.fixed_species,&budget);
        }
        auto root=solve_shock_ps(q,catalog);
        budget.checkpoint();
        out.roots.push_back(std::move(root));
    };

    // Preserve the single gas calculation when one set of fits covers the
    // closed interval. An actual solver failure is not a coverage failure.
    const auto& first=main.segments.front();
    const auto& ids=first.coverage.available;
    const auto tiny=[](double lo,double hi) {
        for(int i=1;i<8 && lo<hi;++i)lo=std::nextafter(lo,hi);
        return lo==hi;
    };
    const auto same_set=[&](const auto& item){return item.coverage.available==ids;};
    bool simple=!missing_required_gas(input,main,first.coverage) &&
        !tiny(input.minimum_K,input.maximum_K) && !ids.empty() &&
        missing_carriers(feed.free,input.fixed_species,main,first.coverage,true).empty() &&
        std::all_of(main.boundaries.begin(),main.boundaries.end(),same_set) &&
        std::all_of(main.segments.begin(),main.segments.end(),same_set) &&
        std::none_of(ids.begin(),ids.end(),[&](auto i){return main.species[i].condensed;});
    if(simple) {
        try {
            evaluate(main,first.coverage,input.minimum_K,input.maximum_K);
            return out;
        } catch(const ShockFitDiscontinuity&) {
            simple=false;
        } catch(const IonCoverageError&) {
            // A required ion or neutral carrier can be confined to a
            // different temperature range. Record the gap in the same
            // way as other segments before trying that range.
            if(!extend_if_missing)throw;
            simple=false;
        } catch(const ShockEnergyUnbracketed&) {
            if(!extend_if_missing)throw;
        }
    }
    out.segmented=true;
    const auto search=[&](const ShockTemperaturePlan& plan) {
        const auto attempt=[&](const ShockTemperatureCoverage& coverage,double lo,double hi) {
            try {
                evaluate(plan,coverage,lo,hi);
            } catch(const CalculationCancelled&) {
                throw;
            } catch(const ShockEnergyUnbracketed&) {
                // Both endpoint states were evaluated, or a boundary missed the target.
            } catch(const std::runtime_error& e) {
                budget.checkpoint();
                std::ostringstream message;
                message.imbue(std::locale::classic());
                message<<"Shock PS: не проверено "<<std::setprecision(17)<<lo;
                if(lo!=hi)message<<"–"<<hi;
                message<<" К. "<<e.what();
                out.warnings.push_back(message.str());
            }
        };
        for(const auto& edge:plan.boundaries)
            attempt(edge.coverage,edge.temperature_K,edge.temperature_K);
        for(const auto& part:plan.segments)if(part.has_interior_point) {
            const double lo=part.first_interior_K,hi=part.last_interior_K;
            if(tiny(lo,hi)) {
                for(double t=lo;;t=std::nextafter(t,hi)) {
                    attempt(part.coverage,t,t);
                    if(t==hi)break;
                }
            } else attempt(part.coverage,lo,hi);
        }
    };
    if(!simple)search(main);
    if(out.roots.empty() && extend_if_missing) {
        double lower=input.minimum_K,upper=input.maximum_K;
        for(const auto& s:main.species)if(!s.synthetic && !s.condensed) {
            budget.checkpoint();
            for(const auto& fit:s.intervals_K) {
                lower=std::min(lower,fit[0]);
                upper=std::max(upper,fit[1]);
            }
        }
        if(extension_bounds) {
            lower=std::max(lower,extension_bounds->at(0));
            upper=std::min(upper,extension_bounds->at(1));
        }
        // The default endpoints have already been checked.
        const double left=std::nextafter(input.minimum_K,lower);
        const double right=std::nextafter(input.maximum_K,upper);
        if(lower<left)search(plan_for(lower,left));
        if(right<upper)search(plan_for(right,upper));
        out.extended=!out.roots.empty();
    }
    // A fitted boundary and its adjacent machine values can all meet
    // the energy tolerance. Never join across an untested temperature,
    // a change of active species, or a switch to the expanding branch.
    if(out.roots.size()>1) {
        std::set<double> edges;
        if(extension_bounds)edges.insert(extension_bounds->begin(),extension_bounds->end());
        for(const auto& s:main.species)if(!s.synthetic)
            for(const auto& fit:s.intervals_K)edges.insert(fit.begin(),fit.end());
        const auto active=[](const ShockResult& root) {
            std::set<std::string> names;
            for(const auto& a:root.tp_result.amounts)if(a.moles>0 || a.trace)names.insert(a.name);
            return names;
        };
        std::sort(out.roots.begin(),out.roots.end(),[](const auto& a,const auto& b) {
            return a.tp_result.temperature_K<b.tp_result.temperature_K;
        });
        double previous=0;
        std::vector<ShockResult> distinct;
        for(auto& root:out.roots) {
            budget.checkpoint();
            const auto t=root.tp_result.temperature_K;
            if(!distinct.empty() && std::nextafter(previous,t)==t &&
               distinct.back().expansion==root.expansion && active(distinct.back())==active(root)) {
                if(edges.count(t) && !edges.count(distinct.back().tp_result.temperature_K))
                    distinct.back()=std::move(root);
            } else distinct.push_back(std::move(root));
            previous=t;
        }
        out.roots=std::move(distinct);
    }
    budget.checkpoint();
    return out;
}

ShockSegmentSearch search_shock_segments(const ShockRequest& input, double jump,
    const std::vector<std::string>& exclusions, const std::vector<Species>& catalog,
    const CalculationBudget& budget) {
    if (!std::isfinite(jump) || jump <= 0)
        throw std::runtime_error("Invalid shock velocity jump");
    if (!input.candidates.empty())
        throw std::runtime_error("Shock segment search requires automatic candidate selection");
    if (input.budget && input.budget != &budget)
        throw std::runtime_error("Conflicting shock segment calculation budgets");
    ShockSegmentSearch out;
    ShockFeed feed;
    try {
        feed=shock_feed(input,exclusions,catalog,budget);
        out.plan = plan_shock_temperature_segments(input.element_moles, input.ionized,
            feed.excluded, input.minimum_K, input.maximum_K, catalog, {}, &budget);
    } catch (const CalculationCancelled& e) {
        out.interrupted = true; out.stop_reason = e.what(); return out;
    }
    const auto& plan = *out.plan;
    out.attempts.resize(plan.segments.size());
    // Populate all metadata before numerical work so unsearched segments retain
    // their coverage even if the shared budget is exhausted later.
    for (std::size_t i = 0; i < plan.segments.size(); ++i) {
        const auto& s = plan.segments[i]; auto& a = out.attempts[i];
        for (auto k : s.coverage.available) {
            const auto& v = plan.species.at(k);
            if(!detail::is_fixed_gas(input.fixed_species,v.name))
                (v.condensed && !input.allow_condensed ? a.omitted_condensed : a.candidates).push_back(v.name);
        }
        for (auto k : s.coverage.unavailable) {
            const auto& v = plan.species.at(k);
            a.unavailable.push_back(v.name);
            if (v.condensed) a.omitted_condensed.push_back(v.name);
        }
    }
    std::size_t retained_traces=0;
    auto scratch=std::make_unique<ShockPressureTrace>();
    for (std::size_t i = plan.segments.size(); i-- > 0;) {
        auto& attempt = out.attempts[i]; const auto& segment = plan.segments[i];
        ShockPressureTrace* trace=nullptr;
        const auto record_scan = [&](ShockSegmentStatus status, const std::exception& e) {
            try { budget.checkpoint(); }
            catch (const CalculationCancelled& stopped) {
                out.interrupted = true;
                out.stop_reason = stopped.what();
                return false;
            }
            if(trace)attempt.expansion_edges=trace->expansion_edges;
            attempt.status = status;
            attempt.error = e.what();
            return true;
        };
        try {
            budget.checkpoint();
            out.attempted_order.push_back(i);
            if (!segment.has_search_interval) throw std::runtime_error("No searchable interior interval");
            if(const auto* gas=missing_required_gas(input,plan,segment.coverage)) {
                // Coverage is known before any pressure trial. In particular
                // the default electron fit may extend beyond every gas.
                attempt.status=ShockSegmentStatus::failed;
                attempt.error=required_gas_error(input,gas->name);
                continue;
            }
            if(auto gap=missing_carriers(feed.free,input.fixed_species,plan,segment.coverage,input.allow_condensed);!gap.empty()) {
                attempt.status=ShockSegmentStatus::failed;
                attempt.error=std::move(gap);
                out.skipped_missing_elements=true;
                continue;
            }
            if (attempt.candidates.empty() && input.fixed_species.empty()) throw std::runtime_error("No available gas candidates");
            if (input.ionized) {
                validate_ion_candidates(feed.free,segment.first_interior_K,attempt.candidates,catalog,true,exclusions,&budget,input.fixed_species);
                validate_ion_candidates(feed.free,segment.last_interior_K,attempt.candidates,catalog,true,exclusions,&budget,input.fixed_species);
                validate_automatic_neutral_coverage(feed.free,attempt.candidates,catalog,exclusions,input.fixed_species,&budget,!input.allow_condensed);
            }
            auto q = input;
            q.minimum_K = segment.first_interior_K;
            q.maximum_K = segment.last_interior_K;
            q.candidates = attempt.candidates;
            q.budget = &budget;
            trace=scratch.get();
            if(retained_traces<8) {attempt.pressure_trace=std::make_shared<ShockPressureTrace>();trace=attempt.pressure_trace.get();++retained_traces;}
            else attempt.pressure_trace_omitted=true;
            auto result = solve_shock_velocity_auto_strict(q, jump, catalog,*trace);
            budget.checkpoint();
            attempt.expansion_edges=trace->expansion_edges;
            attempt.result = std::move(result);
            attempt.status = ShockSegmentStatus::found;
        } catch (const CalculationCancelled& e) {
            out.interrupted = true; out.stop_reason = e.what(); break;
        } catch (const ShockAllSampledEnergyUnbracketed& e) {
            if (!record_scan(ShockSegmentStatus::sampled_unbracketed, e)) break;
        } catch (const ShockSampledVelocityUnbracketed& e) {
            if (!record_scan(ShockSegmentStatus::velocity_unbracketed, e)) break;
        } catch (const std::runtime_error& e) {
            attempt.status = ShockSegmentStatus::failed; attempt.error = e.what();
            out.interrupted=true;out.stop_reason=e.what();break;
        } catch (const std::exception& e) {
            attempt.status=ShockSegmentStatus::failed;attempt.error=e.what();out.interrupted=true;out.stop_reason=e.what();break;
        } catch (...) {
            attempt.status=ShockSegmentStatus::failed;attempt.error="Unknown shock search failure";out.interrupted=true;out.stop_reason=attempt.error;break;
        }
    }
    return out;
}
}
