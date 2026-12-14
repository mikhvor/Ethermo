#include "empirical_mx.hpp"
#include "mx_tv.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace ethermo {
#ifdef ETHERMO_EMPIRICAL_MX_TESTING
namespace testing {
thread_local std::function<int(double)> empirical_mx_unavailable_hook;
void set_empirical_mx_unavailable_hook(std::function<int(double)> hook){empirical_mx_unavailable_hook=std::move(hook);}
thread_local std::function<void(double,double&)> empirical_mx_residual_hook;
void set_empirical_mx_residual_hook(std::function<void(double,double&)> hook){empirical_mx_residual_hook=std::move(hook);}
}
#endif
namespace {
enum class PhaseStatus { gas_only, liquid_only, other };
struct PhaseUnavailable final : std::runtime_error {
    PhaseStatus status;
    explicit PhaseUnavailable(PhaseStatus value):std::runtime_error("Empirical MX probe has no positive gas or solution phase"),status(value){}
};
double correction(const std::array<double,4>& c,double x,double t) {
    const double v=1000*(c[0]+c[1]*t+c[2]*x+c[3]*x*t)*(1-x)*(1-x);
    if(!std::isfinite(v))throw std::runtime_error("Empirical MX correction is not representable");
    return v;
}
}
bool detail::empirical_sodium_potassium(const EmpiricalMXRequest& request,const std::vector<Species>& data) {
    const auto& names=request.solution_species;
    if((names[0]=="Na(L)" && names[1]=="K(L)") || (names[0]=="K(L)" && names[1]=="Na(L)"))return true;
    // At 1100–1300 K both components are liquid. The installed BAS
    // uses one condensed record per substance over all its phases.
    if(!((names[0]=="Na(c)" && names[1]=="K(c)") || (names[0]=="K(c)" && names[1]=="Na(c)")))return false;
    for(const auto& name:names){
        const auto& sp=find_species(data,name);
        if(!sp.condensed || sp.synthetic || sp.charge || sp.reference!="local_astra_bas_unverified")return false;
    }
    return true;
}

EmpiricalMXResult solve_empirical_mx(const EmpiricalMXRequest& r,const std::vector<Species>& data) {
    CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
    const auto* budget=r.budget?r.budget:&local;
    const auto check=[&]{budget->checkpoint();};check();
    if(!std::isfinite(r.temperature_K)||r.temperature_K<=0 || bool(r.pressure_Pa)==bool(r.volume_m3) ||
       (r.pressure_Pa && (!std::isfinite(*r.pressure_Pa)||*r.pressure_Pa<=0)) ||
       (r.volume_m3 && (!std::isfinite(*r.volume_m3)||*r.volume_m3<=0)) || r.gas_species.empty() ||
       r.solution_species[0].empty() || r.solution_species[1].empty() || r.solution_species[0]==r.solution_species[1])
        throw std::invalid_argument("Invalid empirical MX input");
    for(const auto& c:r.coefficients)for(double v:c)if(!std::isfinite(v))throw std::invalid_argument("Invalid empirical MX coefficient");
    for(const auto& name:r.solution_species) {
        const auto& s=find_species(data,name);
        if(!s.condensed||s.charge||s.synthetic)throw std::invalid_argument("Empirical MX requires neutral condensed species");
    }
    IdealTPRequest q;q.temperature_K=r.temperature_K;q.element_moles=r.element_moles;q.gas_species=r.gas_species;q.budget=budget;
    q.condensed_groups.push_back({r.solution_species[0],r.solution_species[1]});
    for(const auto& name:r.pure_condensed_species)q.condensed_groups.push_back({name});
    struct Probe {double x{},f{};IdealTPResult solved;std::array<double,2> d{},dr{};};
    unsigned calls=0,unavailable_calls=0;
    std::optional<IdealTPResult> gas_reference;unsigned verified_gas_only=0;
    auto probe=[&](double x) {
        check();++calls;auto shifted=data;std::array<double,2> delta{correction(r.coefficients[0],x,r.temperature_K),correction(r.coefficients[1],1-x,r.temperature_K)},residual{};
        for(size_t i=0;i<2;++i){
            check();auto it=std::find_if(shifted.begin(),shifted.end(),[&](const Species& s){return s.name==r.solution_species[i];});
            if(it==shifted.end())throw std::invalid_argument("Missing empirical MX species");
            for(auto& interval:it->intervals){check();interval.coefficients[7]+=delta[i]/gas_constant;if(!std::isfinite(interval.coefficients[7]))throw std::runtime_error("Empirical MX data shift is not representable");}
            const auto old=nasa_properties(find_species(data,r.solution_species[i]),r.temperature_K);
            const auto modified=nasa_properties(*it,r.temperature_K);
            residual[i]=(modified.g_rt-old.g_rt)*gas_constant*r.temperature_K-delta[i];
            if(!std::isfinite(residual[i])||std::abs(residual[i])>1e-9*(std::max)(1.0,std::abs(delta[i])))
                throw std::runtime_error("Empirical MX correction verification failed");
        }
        IdealTPResult solved;
        if(r.volume_m3)solved=solve_ideal_tv({r.temperature_K,*r.volume_m3,r.element_moles,q.gas_species,q.condensed_groups,budget},shifted);
        else {q.pressure_Pa=*r.pressure_Pa;solved=solve_ideal_tp(q,shifted);}
        check();if(solved.phase_indices.size()!=solved.result.amounts.size())throw std::runtime_error("Empirical MX phase mapping is invalid");
        double n[2]{},gas=0,other=0;
        for(size_t i=0;i<solved.result.amounts.size();++i){const auto& a=solved.result.amounts[i];
            if(!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Empirical MX amount is invalid");
            if(solved.phase_indices[i]==0)gas+=a.moles;
            if(solved.phase_indices[i]>1)other+=a.moles;
            if(solved.phase_indices[i]==1){if(a.name==r.solution_species[0])n[0]=a.moles;else if(a.name==r.solution_species[1])n[1]=a.moles;else throw std::runtime_error("Empirical MX solution mapping is invalid");}
        }
        if(!std::isfinite(gas)||!std::isfinite(n[0]+n[1]))throw std::runtime_error("Empirical MX phase amounts are not representable");
        if(!(gas>0)||!(n[0]>0)||!(n[1]>0)) {
            auto status=PhaseStatus::other;
            if(other==0 && gas>0 && n[0]==0 && n[1]==0){
                status=PhaseStatus::gas_only;
                if(!gas_reference)gas_reference=solved;
                else {
                    const auto& a=gas_reference->result;const auto& b=solved.result;
                    if(a.amounts.size()!=b.amounts.size() || gas_reference->phase_indices!=solved.phase_indices ||
                       !std::isfinite(a.pressure_Pa) || !std::isfinite(b.pressure_Pa) || a.pressure_Pa<=0 || b.pressure_Pa<=0 ||
                       std::abs(a.pressure_Pa/b.pressure_Pa-1)>1e-9)
                        throw std::runtime_error("Empirical MX gas-only probe mismatch");
                    for(size_t j=0;j<a.amounts.size();++j){check();if(a.amounts[j].name!=b.amounts[j].name ||
                        std::abs(a.amounts[j].moles-b.amounts[j].moles)>1e-9*(std::max)({1e-14,a.amounts[j].moles,b.amounts[j].moles}))
                        throw std::runtime_error("Empirical MX gas-only composition mismatch");}
                }
                ++verified_gas_only;
            }
            if(other==0 && gas==0 && n[0]>0 && n[1]>0)status=PhaseStatus::liquid_only;
            throw PhaseUnavailable(status);
        }
#ifdef ETHERMO_EMPIRICAL_MX_TESTING
        if(testing::empirical_mx_unavailable_hook){const int status=testing::empirical_mx_unavailable_hook(x);
            if(status<0||status>3)throw std::runtime_error("Invalid empirical MX test phase status");
            if(status)throw PhaseUnavailable(status==1?PhaseStatus::gas_only:status==2?PhaseStatus::liquid_only:PhaseStatus::other);}
#endif
        double f=n[0]/(n[0]+n[1])-x;
#ifdef ETHERMO_EMPIRICAL_MX_TESTING
        if(testing::empirical_mx_residual_hook)testing::empirical_mx_residual_hook(x,f);
#endif
        if(!std::isfinite(f))throw std::runtime_error("Empirical MX residual is invalid");
        return Probe{x,f,std::move(solved),delta,residual};
    };
    // Logit-spaced probes cover both dilute limits. Only an explicitly
    // unavailable phase after successful solve may be omitted at scan edges.
    // A finite grid cannot prove completeness or physical phase boundaries.
    constexpr int divisions=64;constexpr double logit_limit=16;
    std::vector<std::optional<Probe>> samples;samples.reserve(divisions+1);std::vector<double> coordinates;coordinates.reserve(divisions+1);std::vector<PhaseStatus> statuses;statuses.reserve(divisions+1);
    for(int i=0;i<=divisions;++i){check();const double z=-logit_limit+2*logit_limit*i/divisions;const double x=1/(1+std::exp(-z));
        coordinates.push_back(x);try{samples.emplace_back(probe(x));statuses.push_back(PhaseStatus::other);}catch(const PhaseUnavailable& e){check();++unavailable_calls;samples.emplace_back(std::nullopt);statuses.push_back(e.status);}}
    auto first=std::find_if(samples.begin(),samples.end(),[](const auto& p){return bool(p);});
    if(first==samples.end() && gas_reference && verified_gas_only==samples.size() &&
       std::all_of(statuses.begin(),statuses.end(),[](PhaseStatus s){return s==PhaseStatus::gas_only;})){
        check();auto& state=gas_reference->result;
        if(!std::isfinite(state.pressure_Pa)||state.pressure_Pa<=0 || (r.pressure_Pa && state.pressure_Pa!=*r.pressure_Pa))throw std::runtime_error("Empirical MX gas-only pressure verification failed");
        ElementVector balance{};double gas=0;std::set<std::string> seen;
        for(size_t i=0;i<state.amounts.size();++i){check();const auto& amount=state.amounts[i];const auto phase=gas_reference->phase_indices[i];
            const auto& sp=find_species(data,amount.name);
            if(!seen.insert(amount.name).second || sp.condensed!=amount.condensed || sp.charge!=0 || (phase==0)==amount.condensed || phase>q.condensed_groups.size() ||
               !std::isfinite(amount.moles) || amount.moles<0 || (phase!=0 && amount.moles!=0))
                throw std::runtime_error("Empirical MX gas-only phase verification failed");
            if(phase==0)gas+=amount.moles;
            for(size_t e=0;e<element_count;++e)balance[e]+=amount.moles*sp.atoms[e];
        }
        ElementVector residual{};for(size_t e=0;e<element_count;++e){residual[e]=balance[e]-r.element_moles[e];const double tol=r.element_moles[e]>0?1e-9*r.element_moles[e]:1e-15;
            if(!std::isfinite(residual[e]) || std::abs(residual[e])>tol)throw std::runtime_error("Empirical MX gas-only element balance failed");}
        const double volume=gas*gas_constant*r.temperature_K/state.pressure_Pa;
        const double eos=volume/state.properties.ideal_gas_volume_m3-1;
        if(!std::isfinite(volume)||volume<=0 || !std::isfinite(eos)||std::abs(eos)>1e-9 || (r.volume_m3 && std::abs(volume/ *r.volume_m3-1)>1e-9))
            throw std::runtime_error("Empirical MX gas-only EOS verification failed");
        check();EmpiricalMXResult out;out.temperature_K=r.temperature_K;out.pressure_Pa=state.pressure_Pa;out.gas_volume_m3=volume;out.gas_only=true;
        out.amounts=std::move(state.amounts);out.phase_indices=std::move(gas_reference->phase_indices);out.element_residuals_mol=residual;
        out.eos_residual_relative=eos;out.unavailable_composition_probes=unavailable_calls;out.composition_evaluations=calls;
        out.estimated_hs_unavailable_reason="No liquid solution was observed; experimental mixing estimates are not reported.";
        out.warnings={"Gas-only composition was consistent across all sampled liquid compositions; no liquid fraction or activity correction is reported.","Unobserved phase islands between samples, global phase stability and uniqueness are not established; result is partial."};
        return out;
    }
    // If the coarse grid has no mixed state, look only between adjacent,
    // positively identified gas-only and liquid-only endpoints. Unknown or
    // pure-phase states are never interpreted as a search direction.
    if(first==samples.end()) {
        std::vector<Probe> discoveries;
        std::vector<std::pair<double,PhaseStatus>> discovery_gaps;
        for(size_t i=1;i<samples.size();++i){
            auto left_status=statuses[i-1],right_status=statuses[i];
            if(left_status==PhaseStatus::other||right_status==PhaseStatus::other||left_status==right_status)continue;
            double left=coordinates[i-1],right=coordinates[i];
            for(unsigned k=0;k<24;++k){check();const double x=left+(right-left)/2;if(x==left||x==right)break;
                try{discoveries.push_back(probe(x));break;}
                catch(const PhaseUnavailable& e){check();++unavailable_calls;discovery_gaps.emplace_back(x,e.status);if(e.status==PhaseStatus::other)break;
                    if(e.status==left_status)left=x;else if(e.status==right_status)right=x;else break;}}
        }
        for(auto& found:discoveries){const auto it=std::lower_bound(coordinates.begin(),coordinates.end(),found.x);const auto index=static_cast<size_t>(it-coordinates.begin());coordinates.insert(it,found.x);samples.insert(samples.begin()+index,std::move(found));statuses.insert(statuses.begin()+index,PhaseStatus::other);}
        for(const auto& gap:discovery_gaps){const auto it=std::lower_bound(coordinates.begin(),coordinates.end(),gap.first);const auto index=static_cast<size_t>(it-coordinates.begin());coordinates.insert(it,gap.first);samples.insert(samples.begin()+index,std::nullopt);statuses.insert(statuses.begin()+index,gap.second);}
        first=std::find_if(samples.begin(),samples.end(),[](const auto& p){return bool(p);});
    }
    if(first==samples.end())throw std::runtime_error("Empirical MX has no usable composition probes");
    // Never construct a bracket across a probe where the observed mixed phase
    // is absent. Separate blocks describe observed local branches only.
    std::vector<std::vector<Probe>> blocks;
    for(size_t i=0;i<samples.size();) {
        if(!samples[i]){++i;continue;}
        blocks.emplace_back();
        while(i<samples.size() && samples[i])blocks.back().push_back(*samples[i++]);
    }
    constexpr double exact=1e-12;
    const auto find_brackets=[&]() {
        std::vector<std::array<double,2>> found;
        for(auto& block:blocks) {
            std::sort(block.begin(),block.end(),[](const Probe& a,const Probe& b){return a.x<b.x;});
            for(size_t i=0;i<block.size();++i) {
                const auto& current=block[i];
                if(std::abs(current.f)<=exact){found.push_back({current.x,current.x});continue;}
                if(i && std::abs(block[i-1].f)>exact && ((block[i-1].f<0)!=(current.f<0)))
                    found.push_back({block[i-1].x,current.x});
            }
        }
        return found;
    };
    auto brackets=find_brackets();
    if(brackets.size()>1)throw std::runtime_error("Empirical MX multiple sampled roots");
    // Search each observed block independently; stop refining its edges once
    // it has a sampled bracket. Unsampled roots remain explicitly unproven.
    const auto block_bracketed=[&](size_t index) {
        const auto& block=blocks[index];
        for(size_t i=0;i<block.size();++i) {
            if(std::abs(block[i].f)<=exact)return true;
            if(i && std::abs(block[i-1].f)>exact && ((block[i-1].f<0)!=(block[i].f<0)))return true;
        }
        return false;
    };
    const auto refine_edge=[&](size_t block_index,double invalid_x,double valid_x){
        for(unsigned n=0;n<20;++n){check();const double x=invalid_x+(valid_x-invalid_x)/2;
            if(x==invalid_x||x==valid_x)break;
            try{auto p=probe(x);blocks[block_index].push_back(std::move(p));valid_x=x;
                brackets=find_brackets();if(brackets.size()>1)throw std::runtime_error("Empirical MX multiple sampled roots");
                if(block_bracketed(block_index))break;}
            catch(const PhaseUnavailable&){check();++unavailable_calls;invalid_x=x;}}
    };
    size_t block_index=0;
    for(size_t i=0;i<samples.size();) {
        if(!samples[i]){++i;continue;}
        const size_t start=i;while(i<samples.size() && samples[i])++i;
        if(!block_bracketed(block_index) && start>0)refine_edge(block_index,coordinates[start-1],coordinates[start]);
        if(!block_bracketed(block_index) && i<samples.size())refine_edge(block_index,coordinates[i],coordinates[i-1]);
        ++block_index;
    }
    brackets=find_brackets();
    if(brackets.empty())throw std::runtime_error("Empirical MX root not bracketed by successful samples");
    if(brackets.size()!=1)throw std::runtime_error("Empirical MX multiple sampled roots");
    const std::array<double,2> sampled_bounds{blocks.front().front().x,blocks.back().back().x};
    auto a=probe(brackets[0][0]);auto b=probe(brackets[0][1]);Probe result=a;
    if(brackets[0][0]!=brackets[0][1]){
        for(unsigned i=0;i<100;++i){check();const double x=a.x+(b.x-a.x)/2;if(x==a.x||x==b.x)throw std::runtime_error("Empirical MX bracket exhausted");
            result=probe(x);if(std::abs(result.f)<=1e-10)break;
            if((a.f<0)==(result.f<0))a=result;else b=result;
        }
    }
    if(!std::isfinite(result.f)||std::abs(result.f)>1e-9)throw std::runtime_error("Empirical MX fixed-point verification failed");
    auto& state=result.solved.result;
    if(!std::isfinite(state.pressure_Pa)||state.pressure_Pa<=0 || (r.pressure_Pa && state.pressure_Pa!=*r.pressure_Pa))throw std::runtime_error("Empirical MX pressure verification failed");
    ElementVector balance{};double gas=0,solution_amounts[2]{};
    std::set<std::string> names;
    for(size_t i=0;i<state.amounts.size();++i){check();const auto& amount=state.amounts[i];const auto phase=result.solved.phase_indices[i];
        if(!names.insert(amount.name).second || (phase==0)==amount.condensed || phase>q.condensed_groups.size())throw std::runtime_error("Empirical MX phase verification failed");
        const auto& species=find_species(data,amount.name);if(species.condensed!=amount.condensed || species.charge!=0)throw std::runtime_error("Empirical MX species verification failed");
        for(size_t e=0;e<element_count;++e)balance[e]+=amount.moles*species.atoms[e];if(phase==0)gas+=amount.moles;
        if(phase==1){if(amount.name==r.solution_species[0])solution_amounts[0]=amount.moles;else if(amount.name==r.solution_species[1])solution_amounts[1]=amount.moles;else throw std::runtime_error("Empirical MX solution mapping is invalid");}
    }
    ElementVector residual{};
    for(size_t e=0;e<element_count;++e){residual[e]=balance[e]-r.element_moles[e];const double tol=r.element_moles[e]>0?1e-9*r.element_moles[e]:1e-15;if(!std::isfinite(residual[e]) || std::abs(residual[e])>tol)throw std::runtime_error("Empirical MX element balance failed");}
    if(!(solution_amounts[0]>0) || !(solution_amounts[1]>0) || !std::isfinite(solution_amounts[0]+solution_amounts[1]))throw std::runtime_error("Empirical MX final solution composition is invalid");
    const double actual_x=solution_amounts[0]/(solution_amounts[0]+solution_amounts[1]);
    std::array<double,2> activity_residual{};
    for(size_t i=0;i<2;++i){const double fraction=i?1-actual_x:actual_x;
        activity_residual[i]=(correction(r.coefficients[i],fraction,r.temperature_K)-result.d[i])/(gas_constant*r.temperature_K);
        if(!std::isfinite(activity_residual[i]) || std::abs(activity_residual[i])>1e-8)throw std::runtime_error("Empirical MX final activity verification failed");}
    const double volume=gas*gas_constant*r.temperature_K/state.pressure_Pa;
    if(!std::isfinite(volume)||volume<=0)throw std::runtime_error("Empirical MX gas volume is invalid");
    const double eos=volume/state.properties.ideal_gas_volume_m3-1;
    if(!std::isfinite(eos)||std::abs(eos)>1e-9 || (r.volume_m3&&std::abs(volume/ *r.volume_m3-1)>1e-9))throw std::runtime_error("Empirical MX EOS verification failed");
    check();EmpiricalMXResult out;out.temperature_K=r.temperature_K;out.pressure_Pa=state.pressure_Pa;out.gas_volume_m3=volume;
    const bool nak=detail::empirical_sodium_potassium(r,data);
    bool supported=nak && r.temperature_K>=1100 && r.temperature_K<=1300;
    for(size_t i=0;i<state.amounts.size();++i) {
        check();const auto& amount=state.amounts[i];if(amount.moles==0)continue;
        const auto phase=result.solved.phase_indices[i];
        if(phase==0) {
            const bool local_pair=amount.name=="NaK" && find_species(data,amount.name).reference=="local_astra_bas_unverified";
            if(amount.name!="K" && amount.name!="Na" && amount.name!="K2" && amount.name!="Na2" && amount.name!="KNa" && !local_pair && amount.name!="Ar")supported=false;
        } else if(phase!=1)supported=false;
    }
    if(supported) {
        double h=0,s=0;const double total_solution=solution_amounts[0]+solution_amounts[1];
        for(size_t i=0;i<state.amounts.size();++i) {
            check();const auto& amount=state.amounts[i];if(amount.moles==0)continue;
            const auto properties=nasa_properties(find_species(data,amount.name),r.temperature_K);
            double hi=amount.moles*properties.h_J_mol,si=amount.moles*properties.s_J_mol_K;
            const auto phase=result.solved.phase_indices[i];
            if(phase==0)si-=gas_constant*amount.moles*(std::log(amount.moles)-std::log(gas)+std::log(state.pressure_Pa)-std::log(standard_pressure));
            else if(phase==1) {
                const size_t component=amount.name==r.solution_species[0]?0:1;
                const double fraction=solution_amounts[component]/total_solution;
                hi+=amount.moles*correction(r.coefficients[component],fraction,r.temperature_K);
                si-=gas_constant*amount.moles*(std::log(amount.moles)-std::log(total_solution));
            }
            if(!std::isfinite(hi)||!std::isfinite(si))throw std::runtime_error("Empirical MX H/S contribution is not representable");
            h+=hi;s+=si;
            if(!std::isfinite(h)||!std::isfinite(s))throw std::runtime_error("Empirical MX H/S estimate is not representable");
        }
        out.estimated_hs=EmpiricalMXEstimatedHS{h,s};
    } else out.estimated_hs_unavailable_reason="Empirical H/S estimates are limited to Na/K at 1100–1300 K with the studied gas set and no other positive condensates.";
    out.amounts=std::move(state.amounts);out.phase_indices=std::move(result.solved.phase_indices);out.element_residuals_mol=residual;
    out.eos_residual_relative=eos;out.fixed_point_residual=result.f;out.correction_J_mol=result.d;out.correction_residual_J_mol=result.dr;
    out.activity_fixed_point_residual_RT=activity_residual;
    out.sampled_composition_bounds=sampled_bounds;out.unavailable_composition_probes=unavailable_calls;
    out.candidate_brackets=std::move(brackets);out.composition_evaluations=calls;
    out.warnings={"Empirical binary activity correction; ASTRA activation rule and thermodynamic properties are not established.","Observed sampled root only: stability, global uniqueness and roots between or beyond samples are not established; condensed volume is ignored."};
    if(out.estimated_hs)out.warnings.push_back("H and S are experimental Na/K estimates on the input basis; the activation rule, thermodynamic consistency and agreement with ASTRA remain unverified. G and Cp are unavailable.");
    if(unavailable_calls)out.warnings.push_back("Some composition probes had no positive gas or solution phase; sampled bounds are an overall minimum and maximum, not a continuous interval. Observed blocks do not establish physical phase boundaries; additional roots may remain unexamined.");
    return out;
}
}
