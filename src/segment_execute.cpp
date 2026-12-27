#include "segment_execute.hpp"
#include "equilibrium_probe.hpp"
#include "entropy_balance.hpp"
#include "calculation_budget.hpp"
#include "fixed_charge_check.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <iomanip>
#include <locale>
#include <cstring>
#include <string_view>
#include <stdexcept>

namespace ethermo {
namespace {
struct ProbeLimit final : std::exception { const char* what() const noexcept override {return "Probe limit reached";} };
struct OutputLimit final : std::exception { const char* what() const noexcept override {return "Output memory limit reached";} };
struct ResultLimit final : std::exception { const char* what() const noexcept override {return "Root result limit reached";} };
struct EntropyCondensed final : std::runtime_error { EntropyCondensed():std::runtime_error("Segmented entropy calculation requires gas-only probes; positive condensed phase"){} };
void check(const CalculationBudget* budget) {if(budget)budget->checkpoint();}
void add(std::size_t& total,std::size_t value,std::size_t max) {
    if(value>max-total)throw OutputLimit{};total+=value;
}
void add_string(std::size_t& total,const std::string& value,std::size_t max) {
    if(value.size()>max/2)throw OutputLimit{};add(total,2*value.size(),max);
}
void append_bounded(std::string& out,std::string_view value,std::size_t max) {
    if(value.size()>max-out.size())throw OutputLimit{};
    out.append(value.data(),value.size());
}
void append_skipped(std::string& out,const std::vector<std::pair<double,std::string>>& skipped,std::size_t max) {
    for(const auto& item:skipped) {
        std::ostringstream t;t.imbue(std::locale::classic());t<<std::setprecision(17)<<item.first;
        append_bounded(out," Skipped ",max);append_bounded(out,t.str(),max);
        append_bounded(out," K: ",max);append_bounded(out,item.second,max);append_bounded(out,".",max);
    }
}
const Species& lookup(const std::vector<Species>& catalog,const std::string& name,const CalculationBudget* budget) {
    for(const auto& item:catalog) {check(budget);if(item.name==name)return item;}
    throw std::runtime_error("Species missing from execution catalog: "+name);
}
bool allowed(const std::string& name,const std::vector<std::string>& names,const std::vector<std::pair<std::string,double>>& fixed) {
    return std::find(names.begin(),names.end(),name)!=names.end() ||
           std::any_of(fixed.begin(),fixed.end(),[&](const auto& x){return x.first==name;});
}
// Even though the only evaluator is the built-in equilibrium solver, verify
// its extensive state independently before HP can use its enthalpy.
void verify_hp_probe(const Result& v,const SegmentPointInput& in,double t,const std::vector<std::string>& names,
                     const std::vector<Species>& catalog,const CalculationBudget* budget) {
    if(v.temperature_K!=t || v.pressure_Pa!=in.pressure_Pa || v.ionized!=in.ionized ||
       !std::isfinite(v.max_kkt_residual) || v.max_kkt_residual<0 || v.max_kkt_residual>1e-8 ||
       !std::isfinite(v.properties.enthalpy_J))throw std::runtime_error("Invalid segmented HP TP state");
    ElementVector atoms{};std::set<std::string> seen;double h=0,abs_h=0,positive=0,negative=0,gas=0;
    for(const auto& a:v.amounts) {
        check(budget);
        if(!seen.insert(a.name).second || !allowed(a.name,names,in.fixed_species) || !std::isfinite(a.moles) || a.moles<0)
            throw std::runtime_error("Invalid segmented HP species result");
        const auto& s=lookup(catalog,a.name,budget);
        if(s.charge!=a.charge || s.condensed!=a.condensed || (!in.ionized && a.charge))throw std::runtime_error("Invalid segmented HP phase or charge");
        for(std::size_t i=0;i<element_count;++i)atoms[i]+=a.moles*s.atoms[i];
        const double contribution=a.moles*nasa_properties(s,t).h_J_mol;
        h+=contribution;abs_h+=std::abs(contribution);
        if(!a.condensed)gas+=a.moles;
        const double charge=a.moles*a.charge;
        if(charge>0)positive+=charge;else negative-=charge;
    }
    // At fixed pressure the built-in TP solver also verifies the stability
    // of an absent gas over independent pure phases. Such a probe
    // can bracket a pressure-based root even when the final state is gaseous.
    const bool pure_condensed=gas==0 && in.fixed_species.empty() &&
        (in.mode==SegmentMode::hp || (in.mode==SegmentMode::ps && in.allow_condensed_entropy)) &&
        detail::fully_condensed(v,in.element_moles,
            [&](const std::string& n)->const Species& {return lookup(catalog,n,budget);});
    if((!(gas>0) && !pure_condensed) || !std::isfinite(gas) || !std::isfinite(h) || !std::isfinite(abs_h))
        throw std::runtime_error("Invalid segmented HP extensive properties");
    for(const auto& name:names)if(!seen.count(name))throw std::runtime_error("Segmented HP omitted a free species");
    for(const auto& fixed:in.fixed_species) {
        check(budget);const auto it=std::find_if(v.amounts.begin(),v.amounts.end(),[&](const Amount& a){return a.name==fixed.first;});
        if(it==v.amounts.end() || it->moles!=fixed.second)throw std::runtime_error("Segmented HP fixed amount mismatch");
    }
    double atom_sum=0;
    for(std::size_t i=0;i<element_count;++i) {
        const double b=in.element_moles[i];atom_sum+=b;
        if(!std::isfinite(atoms[i]) || std::abs(atoms[i]-b)>1e-9*std::max(b,1e-12))throw std::runtime_error("Segmented HP element balance mismatch");
    }
    const double scale=std::max({std::abs(in.target_energy_J),abs_h,gas_constant*t*atom_sum});
    if(!std::isfinite(scale) || scale<=0 || std::abs(h-v.properties.enthalpy_J)>1e-9*scale)throw std::runtime_error("Segmented HP enthalpy mismatch");
    if(in.ionized && !pure_condensed) {
        detail::verify_ionized_charge(v,positive,negative,in.fixed_species,in.allow_negligible_traces,
                                      "Segmented HP charge balance mismatch");
    }
    check(budget);
}
// A scan point and an exact boundary must use the same entropy and phase
// checks as the interior search. No interpolation across a missing fit.
struct CheckedEntropy { double total,scale;bool condensed; };
CheckedEntropy verify_entropy_scan(const Result& v,const SegmentPointInput& input,double t,const std::vector<std::string>& names,const std::vector<Species>& catalog,const CalculationBudget* budget) {
    auto req=input;req.target_energy_J=0;
    if(input.mode==SegmentMode::vs)req.pressure_Pa=v.pressure_Pa;
    double gas=0,atoms=0;
    for(const auto& a:v.amounts) {
        check(budget);
        if(a.condensed && a.moles>0 && !input.allow_condensed_entropy)throw EntropyCondensed{};
        if(!a.condensed)gas+=a.moles;
    }
    verify_hp_probe(v,req,t,names,catalog,budget);
    // verify_hp_probe already checked any zero-gas P,S state. A V,S
    // request still requires positive gas and a representable volume.
    if(!std::isfinite(v.pressure_Pa)||v.pressure_Pa<=0)throw std::runtime_error("Invalid entropy scan gas state");
    const double vol=gas*gas_constant*t/v.pressure_Pa;
    if(!std::isfinite(vol)||(gas>0 && vol<=0)||!std::isfinite(v.properties.ideal_gas_volume_m3)||
       std::abs(v.properties.ideal_gas_volume_m3-vol)>1e-9*vol ||
       (input.mode==SegmentMode::vs && (vol<=0 || std::abs(vol-input.volume_m3)>1e-9*input.volume_m3)))
        throw std::runtime_error("Entropy scan volume mismatch");
    const auto balance=detail::entropy_balance(v,gas,[&](const std::string& n)->const Species& {
        return lookup(catalog,n,budget);
    });
    for(double n:input.element_moles)atoms+=n;
    const double scale=std::max({std::abs(input.target_entropy_J_per_K),balance.absolute,gas_constant*atoms});
    if(!std::isfinite(balance.total)||!std::isfinite(scale)||scale<=0||!std::isfinite(v.properties.entropy_J_per_K)||std::abs(balance.total-v.properties.entropy_J_per_K)>1e-9*scale)throw std::runtime_error("Entropy scan verification failed");
    return {balance.total,scale,balance.condensed};
}
// The verified nickel transition can have dS/dT < 0 despite positive
// printed Cp. Restrict this inverse to one continuous side of that join.
// All samples, including the final repeat, are checked direct P,T or V,T states.
template<class Inverse,class Probe>
std::optional<Inverse> decreasing_nickel_root(const SegmentPointInput& input,double lo,double hi,
        const std::vector<std::string>& names,const std::vector<Species>& catalog,
        const CalculationBudget* budget,unsigned limit,const Probe& probe) {
    if(!input.allow_condensed_entropy || lo<=699 || hi>=701 ||
       !allowed("Ni(c)",names,input.fixed_species))return {};
    const auto& ni=lookup(catalog,"Ni(c)",budget);
    if(!astra_transition_join(ni,700) || !astra_transition_active(ni,lo) ||
       !astra_transition_active(ni,hi) || !(hi<700 || lo>=std::nextafter(700.f,701.f)))return {};
    const auto has_nickel=[](const Result& r) {
        return std::any_of(r.amounts.begin(),r.amounts.end(),[](const auto& a) {
            return a.name=="Ni(c)" && a.condensed && a.moles>0;
        });
    };
    const auto sample=[&](double t) {
        auto state=probe(t);
        const auto balance=verify_entropy_scan(state,input,t,names,catalog,budget);
        return std::make_pair(std::move(state),balance);
    };
    auto left=sample(lo),right=sample(hi);
    if(!has_nickel(left.first) || !has_nickel(right.first))return {};
    const auto target=input.target_entropy_J_per_K;
    double a=left.second.total-target,b=right.second.total-target;
    if(!(a>b))return {};
    constexpr double tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
    const bool lm=std::abs(a)<=tolerance*left.second.scale,rm=std::abs(b)<=tolerance*right.second.scale;
    if(lm && rm)throw std::runtime_error("Ni(c): неоднозначная температура по энтропии.");
    if(!lm && !rm && !(a>0 && b<0))return {};
    const double lower=lo,upper=hi;
    for(unsigned i=0;i<=limit;++i) {
        const double t=lm ? lo : rm ? hi : lo+(hi-lo)/2;
        if(!lm && !rm && (t==lo || t==hi))break;
        if(!lm && !rm && i==limit)break;
        auto mid=sample(t);
        const double f=mid.second.total-target,eps=1e-9*mid.second.scale;
        if(!has_nickel(mid.first) || !std::isfinite(f) || f>a+eps || f<b-eps)
            throw std::runtime_error("Ni(c): убывание энтропии на участке не подтверждено.");
        if(lm || rm || std::abs(f)<=eps) {
            const double delta=std::max((upper-lower)*1e-4,t*1e-7);
            for(double near:{std::max(lower,t-delta),std::min(upper,t+delta)}) {
                if(near==t)continue;
                auto adjacent=sample(near);
                const double change=adjacent.second.total-mid.second.total;
                const double noise=64*std::numeric_limits<double>::epsilon()*std::max(mid.second.scale,adjacent.second.scale);
                if(!has_nickel(adjacent.first) || (near<t ? change : -change)<=noise)
                    throw std::runtime_error("Ni(c): убывание энтропии вблизи решения не подтверждено.");
            }
            auto verified=sample(t);
            const double residual=verified.second.total-target;
            if(!has_nickel(verified.first) || std::abs(residual)>tolerance*verified.second.scale)
                throw std::runtime_error("Ni(c): прямой расчёт не подтвердил заданную энтропию.");
            return Inverse{std::move(verified.first),target,residual,verified.second.scale,{lo,hi},lm || rm ? 0u : i+1,{}};
        }
        if(f>0) {lo=t;a=f;} else {hi=t;b=f;}
    }
    throw std::runtime_error("Ni(c): не удалось уточнить температуру по энтропии.");
}
std::string model_warning(const SegmentPointPlan& point,const SegmentCoverage& coverage,std::size_t max) {
    std::string warning="Only catalog species were considered; missing phases and physical completeness are unverified.";
    if(warning.size()>max)throw OutputLimit{};
    if(!coverage.free_unavailable.empty()) {
        constexpr const char prefix[]=" Unavailable in this segment: ";
        if(sizeof(prefix)-1>max-warning.size())throw OutputLimit{};
        warning+=prefix;
        bool first=true;
        for(const auto id:coverage.free_unavailable) {
            if(id>=point.species.size())throw std::runtime_error("Invalid canonical unavailable species index");
            const auto& name=point.species[id].name;
            const std::size_t separator=first?0:2;
            if(separator>max-warning.size() || name.size()>max-warning.size()-separator)throw OutputLimit{};
            if(!first)warning+=", ";warning+=name;first=false;
        }
        if(warning.size()==max)throw OutputLimit{};
        warning+='.';
    }
    return warning;
}
void charge_result(std::size_t& bytes,const Result& r,std::size_t max) {
    if(r.amounts.size()>max/(2*sizeof(Amount)))throw OutputLimit{};
    add(bytes,2*r.amounts.size()*sizeof(Amount),max);
    for(const auto& a:r.amounts)add_string(bytes,a.name,max);
}
void charge_warnings(std::size_t& bytes,const std::vector<std::string>& warnings,std::size_t max) {
    if(warnings.size()>max/(2*sizeof(std::string)))throw OutputLimit{};
    add(bytes,2*warnings.size()*sizeof(std::string),max);
    for(const auto& w:warnings)add_string(bytes,w,max);
}
}
SegmentExecution execute_segment_search(const std::vector<SegmentPointInput>& points,double minimum_K,double maximum_K,
                                        const std::vector<Species>& catalog,const SegmentExecutionLimits& limits,
                                        const CalculationBudget* budget) {
    if(!limits.max_probes || !limits.max_results || !limits.max_estimated_output_bytes || !limits.max_iterations_per_bracket)
        throw std::invalid_argument("Invalid segment execution limits");
    SegmentExecution output;
    output.plan=plan_temperature_segments(points,minimum_K,maximum_K,catalog,limits.planner,budget);
    std::size_t bytes=0;
    if(output.plan.points.size()>limits.max_estimated_output_bytes/(2*sizeof(SegmentPointExecution)))throw OutputLimit{};
    add(bytes,2*output.plan.points.size()*sizeof(SegmentPointExecution),limits.max_estimated_output_bytes);
    for(const auto& p:output.plan.points) {
        check(budget);
        if(p.segments.size()>limits.max_estimated_output_bytes/(2*sizeof(SegmentAttempt)))throw OutputLimit{};
        add(bytes,2*p.segments.size()*sizeof(SegmentAttempt),limits.max_estimated_output_bytes);
        constexpr std::size_t pending_size=sizeof("Not examined; see execution stop reason")-1;
        if(p.segments.size()>limits.max_estimated_output_bytes/(2*pending_size))throw OutputLimit{};
        add(bytes,2*p.segments.size()*pending_size,limits.max_estimated_output_bytes);
        if(p.boundaries.size()>limits.max_estimated_output_bytes/(2*sizeof(SegmentBoundaryAttempt)))throw OutputLimit{};
        add(bytes,2*p.boundaries.size()*sizeof(SegmentBoundaryAttempt),limits.max_estimated_output_bytes);
        if(p.boundaries.size()>limits.max_estimated_output_bytes/(2*pending_size))throw OutputLimit{};
        add(bytes,2*p.boundaries.size()*pending_size,limits.max_estimated_output_bytes);
    }
    output.points.resize(output.plan.points.size());
    for(std::size_t i=0;i<output.points.size();++i) {output.points[i].segments.resize(output.plan.points[i].segments.size());output.points[i].boundaries.resize(output.plan.points[i].boundaries.size());}
    try {
        for(std::size_t i=0;i<output.plan.points.size();++i) {
            check(budget);const auto& point=output.plan.points[i];
            // Keep the original FIX IDs in the plan. Every probe and its
            // independent verification must use the same local assignment.
            std::optional<SegmentPointInput> local;
            const auto input_for=[&](const SegmentCoverage& coverage)->const SegmentPointInput& {
                if(point.input.fixed_condensates.empty())return point.input;
                if(!local) {
                    local=point.input;
                    local->fixed_condensates.clear();
                }
                for(const auto id:coverage.fixed_available) {
                    check(budget);
                    const auto& phase=point.species.at(id);
                    local->fixed_species.at(phase.fixed_index).first=phase.name;
                }
                return *local;
            };
            const auto configure=[&](auto& request,const SegmentPointInput& input) {
                request.fixed_species=input.fixed_species;
                request.budget=budget;
                request.allow_negligible_traces=input.allow_negligible_traces;
                request.allow_forced_zeros=input.allow_forced_zeros && !input.manual_candidates;
            };
            for(std::size_t j=0;j<point.segments.size();++j) {
                check(budget);auto& attempt=output.points[i].segments[j];const auto& segment=point.segments[j];
                if(!segment.has_search_interval || !segment.coverage.fixed_unavailable.empty() ||
                   (segment.coverage.free_available.empty() && !segment.coverage.fully_fixed) ||
                   segment.coverage.reason!="No calculation performed; roots and stability are unverified") {
                    const std::string& reason=segment.coverage.reason;
                    add_string(bytes,reason,limits.max_estimated_output_bytes);attempt.reason=reason;continue;
                }
                if(output.roots>=limits.max_results)throw ResultLimit{};
                const auto& input=input_for(segment.coverage);
                std::vector<std::string> names;names.reserve(segment.coverage.free_available.size());
                for(const auto id:segment.coverage.free_available) {
                    check(budget);if(id>=point.species.size())throw std::runtime_error("Invalid canonical candidate index");
                    names.push_back(point.species[id].name);
                }
                std::vector<std::pair<double,std::string>> skipped;
                bool uv_condensed_probe=false;
                const auto record_skip=[&](double t,const char* message) {
                    check(budget);const auto n=std::strlen(message);
                    if(n>limits.max_estimated_output_bytes/4)throw OutputLimit{};
                    // Storage, vector growth and eventual warning/report copies.
                    add(bytes,4*n,limits.max_estimated_output_bytes);
                    add(bytes,2*sizeof(std::pair<double,std::string>),limits.max_estimated_output_bytes);
                    add(bytes,256,limits.max_estimated_output_bytes);
                    skipped.emplace_back(t,message);
                    std::ostringstream note;note.imbue(std::locale::classic());note<<std::setprecision(17)<<" Skipped "<<t<<" K: "<<message<<".";
                    attempt.reason+=note.str();
                };
                detail::EquilibriumProbe equilibrium;
                double last_probe_K=0;
                const auto probe=[&](double t) {
                    check(budget);if(output.probes>=limits.max_probes)throw ProbeLimit{};++output.probes;
                    last_probe_K=t;
                    const bool volume=point.input.mode==SegmentMode::uv || point.input.mode==SegmentMode::vs;
                    const bool entropy=point.input.mode==SegmentMode::ps || point.input.mode==SegmentMode::vs;
                    Request q{t,volume?0:point.input.pressure_Pa,point.input.element_moles,names,point.input.ionized};
                    if(volume)q.volume_m3=point.input.volume_m3;
                    q.allow_fixed_condensate_volume=input.allow_fixed_condensate_volume;
                    configure(q,input);
                    Result state;
                    try {state=equilibrium(q,catalog);check(budget);}
                    catch(const TPNumericalError& e) {check(budget);if(entropy)record_skip(t,e.what());throw;}
                    catch(const CalculationCancelled&) {throw;}
                    catch(...) {check(budget);throw;}
                    if(entropy && !input.allow_condensed_entropy) {
                        for(const auto& a:state.amounts)if(a.condensed && a.moles>0)
                            {EntropyCondensed e;record_skip(t,e.what());throw e;}
                    }
                    if(point.input.mode==SegmentMode::uv)
                        for(const auto& a:state.amounts)if(a.condensed && a.moles>0)uv_condensed_probe=true;
                    if(input.mode==SegmentMode::hp)verify_hp_probe(state,input,t,names,catalog,budget);
                    return state;
                };
                const auto solve_bracket=[&](auto& request,auto solver) {
                    try {return solver(request,catalog,probe,limits.max_iterations_per_bracket);}
                    catch(const GasFractionUnderflow& failure) {
                        // Only trim a failed cold endpoint. Never bridge a
                        // failed interior probe, change the list or skip a gap.
                        if(!point.input.ionized_overlay || last_probe_K!=request.minimum_K)throw;
                        double bad=request.minimum_K,good=request.maximum_K;
                        (void)probe(good);
                        for(unsigned k=0;k<52;++k) {
                            const double mid=bad+(good-bad)/2;
                            if(mid==bad || mid==good)break;
                            try {(void)probe(mid);good=mid;}
                            catch(const GasFractionUnderflow&) {bad=mid;}
                        }
                        if(!(good<request.maximum_K))throw;
                        std::ostringstream message;
                        message.imbue(std::locale::classic());
                        message<<std::setprecision(12)<<"Incomp: участок от "<<request.minimum_K<<" до "<<good
                               <<" К не проверен из-за слишком малой доли газа. "<<failure.what();
                        request.minimum_K=good;
                        auto result=solver(request,catalog,probe,limits.max_iterations_per_bracket);
                        result.warnings.push_back(message.str());
                        return result;
                    }
                };
                const auto entropy_search=[&](auto request,auto solver) {
                    request.allow_condensed=input.allow_condensed_entropy;
                    using Inverse=decltype(solve_bracket(request,solver));
                    if(auto nickel=decreasing_nickel_root<Inverse>(input,request.minimum_K,request.maximum_K,
                            names,catalog,budget,limits.max_iterations_per_bracket,probe)) {
                        attempt.decreasing_entropy=true;
                        nickel->warnings.push_back("Ni(c): decreasing entropy verified by direct equilibrium. Volume includes only ideal gas.");
                        return std::move(*nickel);
                    }
                    try {return solve_bracket(request,solver);}
                    catch(const TPNumericalError&) {}
                    catch(const EntropyCondensed&) {}
                    // Fixed-size scan. A failed sample breaks adjacency; an
                    // earlier failed probe must not lie inside a later bracket.
                    bool previous=false;double previous_t=0,previous_f=0;
                    for(unsigned k=0;k<=16;++k) {
                        check(budget);
                        const double t=request.minimum_K+(request.maximum_K-request.minimum_K)*(static_cast<double>(k)/16);
                        std::optional<Result> state;
                        try {
                            state=probe(t);verify_entropy_scan(*state,input,t,names,catalog,budget);
                        } catch(const TPNumericalError&) {previous=false;continue;}
                          catch(const EntropyCondensed&) {previous=false;continue;}
                        const double f=state->properties.entropy_J_per_K-point.input.target_entropy_J_per_K;
                        if(!std::isfinite(f))throw std::runtime_error("Invalid entropy scan residual");
                        const bool blocked=previous && std::any_of(skipped.begin(),skipped.end(),[&](const auto& x){return x.first>=previous_t&&x.first<=t;});
                        if(previous && !blocked && previous_t<t && previous_f<=0 && f>=0) {
                            request.minimum_K=previous_t;request.maximum_K=t;
                            auto result=solver(request,catalog,probe,limits.max_iterations_per_bracket);
                            add(bytes,512,limits.max_estimated_output_bytes);
                            std::ostringstream warning;warning.imbue(std::locale::classic());warning<<std::setprecision(17)<<"Partial search: original bracket ["<<segment.first_interior_K<<", "<<segment.last_interior_K<<"] K; used bracket ["<<previous_t<<", "<<t<<"] K. Unexamined temperatures and other roots remain unverified.";
                            std::string warning_text=warning.str();append_skipped(warning_text,skipped,limits.max_estimated_output_bytes);
                            result.warnings.push_back(std::move(warning_text));return result;
                        }
                        previous=true;previous_t=t;previous_f=f;
                    }
                    check(budget);throw std::runtime_error("No validated entropy bracket found; unexamined temperatures remain unverified.");
                };
                try {
                    const std::string reason="Local root found in this bracket; other roots and zones remain unverified";
                    if(point.input.mode==SegmentMode::hp) {
                        HPRequest r{point.input.pressure_Pa,point.input.target_energy_J,segment.first_interior_K,segment.last_interior_K,
                                    point.input.element_moles,names,"user_direct",{},point.input.ionized};
                        configure(r,input);
                        auto result=solve_bracket(r,[](const auto& request,const auto& data,const auto& eval,unsigned limit) {
                            return solve_hp_with_evaluator(request,data,eval,limit);
                        });
                        result.warnings.push_back(model_warning(point,segment.coverage,limits.max_estimated_output_bytes));
                        charge_result(bytes,result.tp_result,limits.max_estimated_output_bytes);charge_warnings(bytes,result.warnings,limits.max_estimated_output_bytes);
                        add_string(bytes,result.enthalpy_provenance,limits.max_estimated_output_bytes);
                        add_string(bytes,reason,limits.max_estimated_output_bytes);
                        attempt.reason=reason;
                        attempt.hp=std::move(result);
                    } else if(point.input.mode==SegmentMode::uv) {
                        UVRequest r{point.input.volume_m3,point.input.target_energy_J,segment.first_interior_K,segment.last_interior_K,
                                    point.input.element_moles,names,point.input.ionized};
                        r.allow_fixed_condensate_volume=input.allow_fixed_condensate_volume;
                        configure(r,input);
                        auto result=solve_bracket(r,solve_uv_with_evaluator);
                        const bool condensed=std::any_of(result.tv_result.amounts.begin(),result.tv_result.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;});
                        result.tv_result.gas_only_condensed_volume_ignored=condensed;
                        if(uv_condensed_probe && !condensed)result.warnings.push_back("Condensed phase occurred in a UV search probe; its volume was neglected in that probe.");
                        result.warnings.push_back(model_warning(point,segment.coverage,limits.max_estimated_output_bytes));
                        charge_result(bytes,result.tv_result,limits.max_estimated_output_bytes);charge_warnings(bytes,result.warnings,limits.max_estimated_output_bytes);
                        add_string(bytes,reason,limits.max_estimated_output_bytes);
                        attempt.reason=reason;
                        attempt.uv=std::move(result);
                    } else if(point.input.mode==SegmentMode::ps) {
                        PSRequest r{point.input.pressure_Pa,point.input.target_entropy_J_per_K,segment.first_interior_K,segment.last_interior_K,point.input.element_moles,names,point.input.ionized};
                        configure(r,input);
                        auto result=entropy_search(r,solve_ps_with_evaluator);
                        result.warnings.push_back(model_warning(point,segment.coverage,limits.max_estimated_output_bytes));
                        charge_result(bytes,result.tp_result,limits.max_estimated_output_bytes);charge_warnings(bytes,result.warnings,limits.max_estimated_output_bytes);add_string(bytes,reason,limits.max_estimated_output_bytes);
                        attempt.reason=reason;attempt.ps=std::move(result);
                    } else {
                        VSRequest r{point.input.volume_m3,point.input.target_entropy_J_per_K,segment.first_interior_K,segment.last_interior_K,point.input.element_moles,names,point.input.ionized};
                        r.allow_fixed_condensate_volume=input.allow_fixed_condensate_volume;
                        configure(r,input);
                        auto result=entropy_search(r,solve_vs_with_evaluator);
                        result.warnings.push_back(model_warning(point,segment.coverage,limits.max_estimated_output_bytes));
                        charge_result(bytes,result.tv_result,limits.max_estimated_output_bytes);charge_warnings(bytes,result.warnings,limits.max_estimated_output_bytes);add_string(bytes,reason,limits.max_estimated_output_bytes);
                        attempt.reason=reason;attempt.vs=std::move(result);
                    }
                    attempt.status=SegmentAttemptStatus::root;++output.roots;
                    check(budget);
                } catch(const CalculationCancelled&) {throw;}
                  catch(const std::bad_alloc&) {throw;}
                  catch(const std::length_error&) {throw;}
                  catch(const ProbeLimit&) {throw;}
                  catch(const OutputLimit&) {throw;}
                  catch(const ResultLimit&) {throw;}
                  catch(const std::exception& e) {
                      check(budget);
                      const auto error_length=std::strlen(e.what());if(error_length>limits.max_estimated_output_bytes/2)throw OutputLimit{};
                      add(bytes,2*error_length,limits.max_estimated_output_bytes);add(bytes,256,limits.max_estimated_output_bytes);
                      std::string reason;append_bounded(reason,e.what(),limits.max_estimated_output_bytes);append_skipped(reason,skipped,limits.max_estimated_output_bytes);add_string(bytes,reason,limits.max_estimated_output_bytes);
                      if(const auto* miss=dynamic_cast<const InverseBracketError*>(&e))
                          attempt.unmatched_endpoints=miss->endpoints;
                      attempt.reason=std::move(reason);attempt.status=SegmentAttemptStatus::failed;
                  }
            }
            for(std::size_t j=0;j<point.boundaries.size();++j) {
                check(budget);auto& attempt=output.points[i].boundaries[j];const auto& boundary=point.boundaries[j];const auto& coverage=boundary.coverage;
                if(!coverage.fixed_unavailable.empty() || (coverage.free_available.empty() && !coverage.fully_fixed) ||
                   coverage.reason!="No calculation performed; roots and stability are unverified") {
                    add_string(bytes,coverage.reason,limits.max_estimated_output_bytes);attempt.reason=coverage.reason;continue;
                }
                if(output.roots>=limits.max_results)throw ResultLimit{};
                if(output.probes>=limits.max_probes)throw ProbeLimit{};
                const auto& input=input_for(coverage);
                std::vector<std::string> names;names.reserve(coverage.free_available.size());
                for(const auto id:coverage.free_available) {check(budget);if(id>=point.species.size())throw std::runtime_error("Invalid canonical candidate index");names.push_back(point.species[id].name);}
                try {
                    // A shared endpoint is resolved by the catalog's own
                    // convention. Overlapping or unordered fits are ambiguous.
                    const auto validate_order=[&](const std::string& name) {
                        const auto& ranges=lookup(catalog,name,budget).intervals;
                        for(std::size_t k=1;k<ranges.size();++k) {
                            check(budget);const auto& a=ranges[k-1];const auto& b=ranges[k];
                            if(b.minimum_K<a.minimum_K || (b.minimum_K<a.maximum_K && boundary.temperature_K>=b.minimum_K && boundary.temperature_K<=a.maximum_K))
                                throw std::runtime_error("Ambiguous or unordered thermodynamic intervals at boundary: "+name);
                        }
                    };
                    for(const auto& name:names)validate_order(name);
                    for(const auto& fixed:input.fixed_species)validate_order(fixed.first);
                    if(point.input.mode==SegmentMode::uv && !input.allow_fixed_condensate_volume)
                        for(const auto& fixed:input.fixed_species)if(lookup(catalog,fixed.first,budget).condensed)
                            throw std::runtime_error("UV FIX requires gas species: "+fixed.first);
                    ++output.probes;
                    const bool volume=point.input.mode==SegmentMode::uv || point.input.mode==SegmentMode::vs;
                    const bool entropy=point.input.mode==SegmentMode::ps || point.input.mode==SegmentMode::vs;
                    Request q{boundary.temperature_K,volume?0:point.input.pressure_Pa,point.input.element_moles,names,point.input.ionized};
                    if(volume)q.volume_m3=point.input.volume_m3;
                    q.allow_fixed_condensate_volume=input.allow_fixed_condensate_volume;
                    configure(q,input);
                    auto state=solve(q,catalog);check(budget);
                    auto verification_input=input;
                    if(volume) {
                        if(!std::isfinite(state.pressure_Pa)||state.pressure_Pa<=0 || !std::isfinite(state.properties.ideal_gas_volume_m3) || std::abs(state.properties.ideal_gas_volume_m3-point.input.volume_m3)>1e-9*point.input.volume_m3)
                            throw std::runtime_error("Segmented UV volume mismatch");
                        double gas=0;for(const auto& a:state.amounts)if(!a.condensed)gas+=a.moles;
                        const double pv=state.pressure_Pa*point.input.volume_m3,ideal=gas*gas_constant*boundary.temperature_K;
                        if(!std::isfinite(pv)||!std::isfinite(ideal)||pv<=0||std::abs(pv-ideal)>1e-9*std::max(pv,ideal))throw std::runtime_error("Segmented UV equation of state mismatch");
                        verification_input.pressure_Pa=state.pressure_Pa;
                    }
                    if(entropy) {
                        const auto checked=verify_entropy_scan(state,input,boundary.temperature_K,names,catalog,budget);
                        const double scale=checked.scale,residual=checked.total-point.input.target_entropy_J_per_K;
                        if(!std::isfinite(residual))throw std::runtime_error("Invalid boundary entropy state");
                        if(std::abs(residual)>(1e-8+64*std::numeric_limits<double>::epsilon())*scale) {
                            attempt.unmatched_property_SI=checked.total;
                            throw std::runtime_error("Boundary entropy does not match target");
                        }
                        state.gas_only_condensed_volume_ignored=volume && checked.condensed;
                        std::string reason="Local boundary match; it may duplicate a nearby interval root; other roots and zones remain unverified";
                        if(checked.condensed)reason+=" Pure condensed phases contribute to entropy. Volume includes only ideal gas.";
                        charge_result(bytes,state,limits.max_estimated_output_bytes);add_string(bytes,reason,limits.max_estimated_output_bytes);
                        attempt.reason=reason;attempt.entropy_residual_J_per_K=residual;attempt.entropy_scale_J_per_K=scale;attempt.state=std::move(state);attempt.status=SegmentAttemptStatus::root;++output.roots;check(budget);continue;
                    }
                    verify_hp_probe(state,verification_input,boundary.temperature_K,names,catalog,budget);
                    double absolute_h=0,atoms=0;
                    for(const auto& a:state.amounts){check(budget);absolute_h+=std::abs(a.moles*nasa_properties(lookup(catalog,a.name,budget),boundary.temperature_K).h_J_mol);}
                    for(double n:point.input.element_moles)atoms+=n;
                    const double pv=point.input.mode==SegmentMode::uv?state.pressure_Pa*point.input.volume_m3:0;
                    const double energy=state.properties.enthalpy_J-pv;
                    const double scale=std::max({std::abs(point.input.target_energy_J),absolute_h,std::abs(pv),gas_constant*boundary.temperature_K*atoms});
                    const double residual=energy-point.input.target_energy_J;
                    if(!std::isfinite(energy)||!std::isfinite(scale)||scale<=0||!std::isfinite(residual))throw std::runtime_error("Invalid boundary energy");
                    constexpr double tol=1e-8+64*std::numeric_limits<double>::epsilon();
                    if(std::abs(residual)>tol*scale) {
                        attempt.unmatched_property_SI=energy;
                        throw std::runtime_error("Boundary energy does not match target");
                    }
                    const bool uv_condensed=point.input.mode==SegmentMode::uv && std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;});
                    state.gas_only_condensed_volume_ignored=uv_condensed;
                    const std::string reason=uv_condensed?"Local boundary match; condensed phase volume is neglected, specified volume is the ideal gas volume; it may duplicate a nearby interval root; other roots and zones remain unverified":"Local boundary match; it may duplicate a nearby interval root; other roots and zones remain unverified";
                    charge_result(bytes,state,limits.max_estimated_output_bytes);add_string(bytes,reason,limits.max_estimated_output_bytes);
                    attempt.reason=reason;attempt.residual_J=residual;attempt.energy_scale_J=scale;attempt.state=std::move(state);attempt.status=SegmentAttemptStatus::root;++output.roots;
                    check(budget);
                } catch(const CalculationCancelled&) {throw;}
                  catch(const std::bad_alloc&) {throw;}
                  catch(const std::length_error&) {throw;}
                  catch(const ProbeLimit&) {throw;}
                  catch(const OutputLimit&) {throw;}
                  catch(const ResultLimit&) {throw;}
                  catch(const std::exception& e) {check(budget);std::string reason=e.what();add_string(bytes,reason,limits.max_estimated_output_bytes);attempt.reason=std::move(reason);attempt.status=SegmentAttemptStatus::failed;}
            }
        }
        check(budget);
        output.stop_reason=segment_search_finished;
    } catch(const CalculationCancelled& e) {output.stop_reason=e.what();}
      catch(const std::bad_alloc&) {output.stop_reason="out of memory";}
      catch(const std::length_error&) {output.stop_reason="size limit";}
      catch(const ProbeLimit& e) {output.stop_reason=e.what();}
      catch(const OutputLimit& e) {output.stop_reason=e.what();}
      catch(const ResultLimit& e) {output.stop_reason=e.what();}
    return output;
}
}
