#include "empirical_mx_inverse.hpp"
#include "mx_ps.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace ethermo {
#ifdef ETHERMO_EMPIRICAL_MX_INVERSE_TESTING
namespace testing {
thread_local std::function<void(size_t,double&,bool&,std::vector<std::string>&)> empirical_inverse_probe_hook;
void set_empirical_inverse_probe_hook(std::function<void(size_t,double&,bool&,std::vector<std::string>&)> h){empirical_inverse_probe_hook=std::move(h);}
}
#endif
namespace {
struct Trial { EmpiricalMXResult state; double value{},residual{},scale{}; std::vector<std::string> active; };
void reason(EmpiricalMXInverseProbe& p,const char* s) noexcept {size_t i=0;if(!s)return;for(;i+1<p.reason.size()&&s[i];++i){auto c=static_cast<unsigned char>(s[i]);p.reason[i]=c>=32&&c<127?char(c):'?';}p.reason[i]=0;p.reason_truncated=s[i]!=0;}
}
EmpiricalMXInverseResult solve_empirical_mx_inverse(const EmpiricalMXInverseRequest& input,const std::vector<Species>& data) {
    EmpiricalMXInverseTrace local_trace;auto& trace=input.trace?*input.trace:local_trace;trace=EmpiricalMXInverseTrace{};
    trace.requested_temperature_K={input.minimum_K,input.maximum_K};
    CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(120));
    if(input.budget && input.base.budget && input.budget!=input.base.budget)throw std::runtime_error("Conflicting empirical inverse budgets");
    const auto* budget=input.budget?input.budget:(input.base.budget?input.base.budget:&local);
    const auto check=[&]{budget->checkpoint();};check();
    if(!std::isfinite(input.target)||!std::isfinite(input.minimum_K)||!std::isfinite(input.maximum_K)||
       input.minimum_K<=0||input.minimum_K>=input.maximum_K||bool(input.base.pressure_Pa)==bool(input.base.volume_m3))
        throw std::invalid_argument("Invalid empirical MX inverse input");
    if(input.property!=EmpiricalMXInverseProperty::enthalpy && input.property!=EmpiricalMXInverseProperty::internal_energy && input.property!=EmpiricalMXInverseProperty::entropy)
        throw std::invalid_argument("Invalid empirical MX inverse property");
    if(input.property==EmpiricalMXInverseProperty::internal_energy && !input.base.volume_m3)
        throw std::invalid_argument("Empirical U inverse requires volume");
    const double lo=(std::max)(1100.,input.minimum_K),hi=(std::min)(1300.,input.maximum_K);
    trace.searched_temperature_K={lo,hi};
    if(lo>=hi)throw std::runtime_error("Empirical inverse has no searchable interval within 1100–1300 K");
    const auto& base=input.base;
    if(!detail::empirical_sodium_potassium(base,data))
        throw std::runtime_error("Empirical inverse H/S estimates require Na/K liquid solution");
    std::vector<std::string> all=base.gas_species;
    all.insert(all.end(),base.solution_species.begin(),base.solution_species.end());
    all.insert(all.end(),base.pure_condensed_species.begin(),base.pure_condensed_species.end());
    std::set<std::string> unique;
    for(const auto& name:all){check();if(!unique.insert(name).second)throw std::runtime_error("Duplicate empirical inverse species");
        validate_mx_ps_species_range(find_species(data,name),lo,hi);}
    // Restrict this check to caller-selected phases. DEL/manual exclusions are
    // intentional; completeness of automatic selection remains caller-owned.
    for(const auto& name:all){check();const auto& s=find_species(data,name);if(!s.condensed)continue;
        for(const auto& v:s.intervals)for(double edge:{v.minimum_K,v.maximum_K})
            if(edge>lo&&edge<hi)throw std::runtime_error("Empirical inverse crosses a condensed data boundary: "+s.name);}
    for(const auto& selected:base.solution_species)for(const auto& name:base.pure_condensed_species){check();const auto& s=find_species(data,name);const auto& chosen=find_species(data,selected);
        if(!s.condensed||s.synthetic||s.charge||s.name==selected||s.atoms!=chosen.atoms)continue;
        for(const auto& v:s.intervals)if(v.maximum_K>lo && v.minimum_K<hi)
            throw std::runtime_error("Empirical inverse has a competing condensed phase: "+s.name);}
    EmpiricalMXInverseResult out;out.property=input.property;out.target=input.target;
    out.requested_temperature_K={input.minimum_K,input.maximum_K};out.searched_temperature_K={lo,hi};
    auto probe=[&](double t,EmpiricalMXInverseProbe& record,size_t index)->std::optional<Trial>{record=EmpiricalMXInverseProbe{};record.temperature_K=t;record.status=EmpiricalMXInverseProbeStatus::started;
      try {check();auto q=base;q.temperature_K=t;q.budget=budget;
        auto state=solve_empirical_mx(q,data);check();if(state.gas_only||!state.estimated_hs){record.status=EmpiricalMXInverseProbeStatus::unavailable;reason(record,state.estimated_hs_unavailable_reason.c_str());return {};}
        const auto h=state.estimated_hs->enthalpy_J,s=state.estimated_hs->entropy_J_per_K;
        const double value=input.property==EmpiricalMXInverseProperty::enthalpy?h:
            input.property==EmpiricalMXInverseProperty::entropy?s:h-state.pressure_Pa*state.gas_volume_m3;
        if(!std::isfinite(value)||!std::isfinite(h)||!std::isfinite(s))throw std::runtime_error("Invalid empirical inverse property");
        const double scale=(std::max)({1.,std::abs(value),std::abs(input.target)});
        std::vector<std::string> active;for(size_t i=0;i<state.amounts.size();++i){check();const auto& a=state.amounts[i];
            if(a.condensed && a.moles>0)active.push_back(a.name);}
        std::sort(active.begin(),active.end());double residual=value-input.target;
#ifdef ETHERMO_EMPIRICAL_MX_INVERSE_TESTING
        bool available=true;
        if(index<9 && testing::empirical_inverse_probe_hook)testing::empirical_inverse_probe_hook(index,residual,available,active);
        check();if(!available){record.status=EmpiricalMXInverseProbeStatus::unavailable;reason(record,"Injected unavailable probe");return {};}
#else
        (void)index;
#endif
        if(!std::isfinite(residual))throw std::runtime_error("Invalid empirical inverse residual");
        record.status=EmpiricalMXInverseProbeStatus::ok;record.residual=residual;return Trial{std::move(state),value,residual,scale,std::move(active)};
      }catch(const CalculationCancelled& e){record.status=e.reason()==CalculationCancelled::Reason::deadline?EmpiricalMXInverseProbeStatus::deadline:EmpiricalMXInverseProbeStatus::cancelled;reason(record,e.what());throw;}
       catch(const std::exception& e){reason(record,e.what());try{check();}catch(const CalculationCancelled& stop){record.status=stop.reason()==CalculationCancelled::Reason::deadline?EmpiricalMXInverseProbeStatus::deadline:EmpiricalMXInverseProbeStatus::cancelled;throw;}record.status=EmpiricalMXInverseProbeStatus::fatal;throw;}
       catch(...){reason(record,"Unknown exception");try{check();}catch(const CalculationCancelled& stop){record.status=stop.reason()==CalculationCancelled::Reason::deadline?EmpiricalMXInverseProbeStatus::deadline:EmpiricalMXInverseProbeStatus::cancelled;throw;}record.status=EmpiricalMXInverseProbeStatus::fatal;throw;}};
    std::array<std::optional<Trial>,9> trials;
    for(size_t i=0;i<trials.size();++i){double t=lo+(hi-lo)*double(i)/8.;if(i==8)t=hi;
        auto value=probe(t,trace.probes[i],i);if(value)trials[i]=std::move(value);}
    constexpr double tolerance=1e-8;
    std::vector<std::array<size_t,2>> brackets;
    for(size_t i=0;i<trials.size();++i){if(!trials[i])continue;const auto& x=*trials[i];
        if(std::abs(x.residual)<=tolerance*x.scale){brackets.push_back({i,i});continue;}
        if(i && trials[i-1]){const auto& a=*trials[i-1];if(a.active!=x.active)continue;
            if(std::abs(a.residual)>tolerance*a.scale && ((a.residual<0)!=(x.residual<0)))brackets.push_back({i-1,i});}}
    if(brackets.empty())throw std::runtime_error("Empirical inverse found no usable sampled bracket");
    if(brackets.size()!=1)throw std::runtime_error("Empirical inverse found multiple sampled brackets");
    const auto& first=*trials[brackets[0][0]];
    double left=first.state.temperature_K,right=trials[brackets[0][1]]->state.temperature_K;
    Trial result=first;unsigned iterations=0;
    for(unsigned i=1;left!=right && i<=80;++i){
        check();const double t=left+(right-left)/2;
        if(t==left||t==right)throw std::runtime_error("Empirical inverse bracket exhausted");
        ++trace.refinement_count;auto p=probe(t,trace.refinement,9);if(!p)throw std::runtime_error("Empirical inverse encountered unavailable state inside bracket");
        if(p->active!=first.active)throw std::runtime_error("Empirical inverse active phases changed inside bracket");
        result=std::move(*p);iterations=i;if(std::abs(result.residual)<=tolerance*result.scale)break;
        // Refinement preserves the sign at each endpoint and the active phases.
        if((first.residual<0)==(result.residual<0))left=t;else right=t;
    }
    if(!std::isfinite(result.residual)||std::abs(result.residual)>tolerance*result.scale)
        throw std::runtime_error("Empirical inverse residual verification failed");
    const double t0=result.state.temperature_K,step=(std::max)((hi-lo)*1e-5,std::abs(t0)*1e-7);
    for(double t:{(std::max)(lo,t0-step),(std::min)(hi,t0+step)})if(t!=t0){
        ++trace.refinement_count;auto neighbor=probe(t,trace.refinement,9);
        if(!neighbor || neighbor->active!=result.active)throw std::runtime_error("Empirical inverse local phase unavailable or changed");}
    // Reconstruct H and ideal-mixing S from the original catalog, not the
    // shifted temporary NASA data used internally by the forward solver.
    const auto& state=result.state;
    if(!state.estimated_hs||!state.correction_J_mol||state.amounts.size()!=state.phase_indices.size())
        throw std::runtime_error("Empirical inverse final properties unavailable");
    double gas=0,liquid=0,component[2]{};for(size_t i=0;i<state.amounts.size();++i){check();const auto& a=state.amounts[i];
        if(!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Invalid empirical inverse final amount");
        if(state.phase_indices[i]==0)gas+=a.moles;else if(state.phase_indices[i]==1){liquid+=a.moles;
            if(a.name==base.solution_species[0])component[0]+=a.moles;else if(a.name==base.solution_species[1])component[1]+=a.moles;else throw std::runtime_error("Invalid empirical inverse solution mapping");}}
    if(!std::isfinite(gas)||!std::isfinite(liquid)||gas<=0||liquid<=0)throw std::runtime_error("Invalid empirical inverse final phases");
    double h=0,s=0,hs=0,ss=0;
    for(size_t i=0;i<state.amounts.size();++i){check();const auto& a=state.amounts[i];if(a.moles==0)continue;
        const auto phase=state.phase_indices[i];const auto properties=nasa_properties(find_species(data,a.name),state.temperature_K);
        double correction=0;if(phase==0)correction=std::log(a.moles)-std::log(gas)+std::log(state.pressure_Pa)-std::log(standard_pressure);
        else if(phase==1)correction=std::log(a.moles)-std::log(liquid);
        double extra=0;if(phase==1){const size_t j=a.name==base.solution_species[0]?0:1;const double x=component[j]/liquid;const auto& c=base.coefficients[j];
            extra=1000*(c[0]+c[1]*state.temperature_K+c[2]*x+c[3]*x*state.temperature_K)*(1-x)*(1-x);}
        const double hp=a.moles*(properties.h_J_mol+extra),sp=a.moles*(properties.s_J_mol_K-gas_constant*correction);
        if(!std::isfinite(hp)||!std::isfinite(sp))throw std::runtime_error("Invalid empirical inverse reconstructed properties");
        h+=hp;s+=sp;hs+=std::abs(hp);ss+=std::abs(sp);}
    if(!std::isfinite(h)||!std::isfinite(s)||!std::isfinite(hs)||!std::isfinite(ss)||
       std::abs(h-state.estimated_hs->enthalpy_J)>1e-9*(std::max)({1.,hs,std::abs(h)})||
       std::abs(s-state.estimated_hs->entropy_J_per_K)>1e-9*(std::max)({1.,ss,std::abs(s)}))
        throw std::runtime_error("Empirical inverse H/S verification failed");
    const double verified=input.property==EmpiricalMXInverseProperty::enthalpy?h:
        input.property==EmpiricalMXInverseProperty::entropy?s:h-state.pressure_Pa*state.gas_volume_m3;
    if(!std::isfinite(verified)||std::abs(verified-input.target)>tolerance*result.scale)
        throw std::runtime_error("Empirical inverse independently reconstructed target failed");
    result.residual=verified-input.target;
    check();out.state=std::move(result.state);out.residual=result.residual;out.scale=result.scale;
    out.final_bracket_K={left,right};out.iterations=iterations;out.probes=trace.probes;
    out.warnings={"Partial empirical inverse on sampled temperatures only; unexamined roots, phase stability and global uniqueness are not established.",
        "H/S are empirical estimates on limited Na/K data; coefficient activation, thermodynamic consistency and the input energy/entropy reference are not established."};
    return out;
}
}
