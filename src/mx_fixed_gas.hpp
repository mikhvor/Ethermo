#pragma once

#include "ideal_equilibrium.hpp"
#include "mx_gas_traces.hpp"
#include "mx_diluted_traces.hpp"
#include "calculation_budget.hpp"
#include <algorithm>
#include <optional>

namespace ethermo::detail {

inline void verify_mx_fixed_balance(Result& state,const ElementVector& total,
        const std::vector<Species>& data,const CalculationBudget& budget) {
    state.input_element_moles=total;
    ElementVector used{};
    for(const auto& amount:state.amounts) {
        budget.checkpoint();
        const auto& row=find_species(data,amount.name);
        for(size_t e=0;e<element_count;++e)used[e]+=row.atoms[e]*amount.moles;
    }
    for(size_t e=0;e<element_count;++e) {
        state.element_residuals_mol[e]=used[e]-total[e];
        if(!std::isfinite(used[e]) || std::abs(state.element_residuals_mol[e])>1e-9*total[e])
            throw TPNumericalError("MX: element balance failed after adding fixed products");
    }
}

// A fixed pure condensate consumes atoms but contributes neither gas
// pressure nor mixing entropy. It is not a variable of the solution
// kernel. Expose one distinct phase per fixed species to inverse probes.
inline void append_mx_fixed_phases(IdealTPResult& solved,size_t free_groups,
        const ElementVector& total,const std::vector<std::pair<std::string,double>>& fixed,
        const std::vector<Species>& data,const CalculationBudget& budget) {
    auto& state=solved.result;
    auto& props=state.properties;
    for(const auto& item:fixed) {
        budget.checkpoint();
        const auto& row=find_species(data,item.first);
        if(!row.condensed || row.charge || !(item.second>0) || !std::isfinite(item.second) ||
           std::any_of(state.amounts.begin(),state.amounts.end(),[&](const auto& a){return a.name==item.first;}))
            throw TPNumericalError("MX: invalid fixed condensate");
        const auto q=nasa_properties(row,state.temperature_K);
        props.enthalpy_J+=item.second*q.h_J_mol;
        props.entropy_J_per_K+=item.second*q.s_J_mol_K;
        props.frozen_heat_capacity_J_per_K+=item.second*q.cp_J_mol_K;
        state.amounts.push_back({item.first,true,item.second});
        solved.phase_indices.push_back(++free_groups);
    }
    props.gibbs_energy_J=props.enthalpy_J-state.temperature_K*props.entropy_J_per_K;
    if(!std::isfinite(props.enthalpy_J) || !std::isfinite(props.entropy_J_per_K) ||
       !std::isfinite(props.gibbs_energy_J) || !std::isfinite(props.frozen_heat_capacity_J_per_K))
        throw TPNumericalError("MX: nonfinite properties with fixed condensates");
    verify_mx_fixed_balance(state,total,data,budget);
}

// A single-element gas that exhausts that element is its only carrier.
// The element balance already fixes its amount. Keeping these equations
// in the solve avoids a singular gas-free trial at the imposed pressure.
inline bool independent_mx_carriers(const IdealTPRequest& request,const ElementVector& total,
        const std::vector<std::pair<std::string,double>>& fixed,const std::vector<Species>& data) {
    if(request.gas_species.empty() || fixed.empty() ||
       std::none_of(request.condensed_groups.begin(),request.condensed_groups.end(),
                    [](const auto& group){return group.size()>1;}))return false;
    // A trace carrier can be representable as a FIX even when its
    // element would be outside the joint Newton system's scaling range.
    const auto scale=*std::max_element(total.begin(),total.end());
    if(request.gas_species.size()+fixed.size()>512 ||
       std::any_of(total.begin(),total.end(),[&](double n){return n>0 && n/scale<=1e-12;}))return false;
    auto restored=request.element_moles;
    for(const auto& [name,n]:fixed) {
        const auto& row=find_species(data,name);
        if(row.charge || row.condensed || !(n>0))return false;
        bool independent=false;
        for(size_t e=0;e<element_count;++e)if(row.atoms[e]) {
            if(independent || !(row.atoms[e]>0) || restored[e]!=0)return false;
            restored[e]=n*row.atoms[e];
            independent=true;
        }
        if(!independent)return false;
    }
    return restored==total;
}

// Restore the exact entered amounts after convergence. At fixed P the
// change in gas moles shifts every free log activity by log(n_old/n_new).
// At fixed V the pressure changes instead. Include both terms in S.
inline void restore_mx_carriers(Result& state,size_t first,
        const std::vector<std::pair<std::string,double>>& fixed,const ElementVector& total,
        std::optional<double> volume,const std::vector<Species>& data,const CalculationBudget& budget) {
    const auto fail=[] {throw TPNumericalError("MX: fixed carrier verification failed");};
    double old_gas=0,gas=0;
    for(size_t i=0;i<state.amounts.size();++i)if(!state.amounts[i].condensed) {
        old_gas+=state.amounts[i].moles;
        gas+=i<first ? state.amounts[i].moles : fixed.at(i-first).second;
    }
    const double t=state.temperature_K,old_p=state.pressure_Pa;
    const double log_rt=std::log(gas_constant)+std::log(t);
    const double p=volume ? std::exp(std::log(gas)+log_rt-std::log(*volume)) : old_p;
    const double v=volume ? *volume : std::exp(std::log(gas)+log_rt-std::log(p));
    if(!(p>0 && v>0) || !std::isfinite(p) || !std::isfinite(v))fail();
    const double shift=std::log(p/old_p)-std::log(gas/old_gas);
    if(!std::isfinite(shift) || std::abs(shift)>1e-10)fail();
    auto& props=state.properties;
    props.entropy_J_per_K-=gas_constant*gas*shift;
    for(size_t i=0;i<fixed.size();++i) {
        budget.checkpoint();
        auto& carrier=state.amounts.at(first+i);
        const auto& [name,n]=fixed[i];
        if(carrier.name!=name || carrier.condensed || carrier.trace || carrier.charge ||
           !(carrier.moles>0) || std::abs(carrier.moles/n-1)>1e-10)fail();
        const auto q=nasa_properties(find_species(data,name),t);
        const double partial=std::log(carrier.moles)-std::log(old_gas)+std::log(old_p)-std::log(standard_pressure);
        const double delta=n-carrier.moles;
        props.entropy_J_per_K+=delta*(q.s_J_mol_K-gas_constant*partial)-gas_constant*n*std::log1p(delta/carrier.moles);
        props.enthalpy_J+=delta*q.h_J_mol;
        props.frozen_heat_capacity_J_per_K+=delta*q.cp_J_mol_K;
        carrier.moles=n;
    }
    props.gibbs_energy_J=props.enthalpy_J-t*props.entropy_J_per_K;
    if(!std::isfinite(props.entropy_J_per_K) || !std::isfinite(props.enthalpy_J) ||
       !std::isfinite(props.frozen_heat_capacity_J_per_K) || !std::isfinite(props.gibbs_energy_J))fail();
    props.ideal_gas_volume_m3=v;
    state.pressure_Pa=p;
    state.max_kkt_residual+=std::abs(shift);
    if(!(state.max_kkt_residual<=1e-8))fail();
    // If exact restoration changed a trace classification, recompute
    // the free gas at the correct dilution rather than relabeling it.
    for(const auto& a:state.amounts)
        if(!a.condensed && a.moles>0 && a.moles/gas<std::numeric_limits<double>::min())fail();
    verify_mx_trace_properties(state,data,total,true);
    verify_mx_fixed_balance(state,total,data,budget);
}

// Neutral fixed gases share the volume of the equilibrating gases. At
// fixed V the free solve already has the correct partial pressures. At
// fixed P find the free pressure that leaves exactly F*RT/V for FIX.
// The free solver must use the remaining atoms and omit all pinned gases.
template<class SolveFree>
IdealTPResult solve_mx_fixed_gas(double pressure,std::optional<double> volume,const IdealTPRequest& request,
        const ElementVector& total,const std::vector<std::pair<std::string,double>>& fixed,
        const std::vector<Species>& data,const CalculationBudget& budget,SolveFree solve_free) {
    double fixed_moles=0;
    for(const auto& item:fixed) {
        const auto& row=find_species(data,item.first);
        const auto sum=fixed_moles+item.second;
        if(row.condensed || row.charge || !(item.second>0) || !std::isfinite(sum) ||
           (fixed_moles>0 && (sum==fixed_moles || sum==item.second)))
            throw TPNumericalError("MX: invalid neutral gas FIX");
        fixed_moles=sum;
    }
    const auto fail=[] {throw TPNumericalError("MX: не подтверждён баланс давления свободных и фиксированных газов.");};
    double lower=0,upper=pressure,trial=pressure;
    // When DEL and FIX leave only condensed products to equilibrate,
    // use their TP solution. The fixed gases alone occupy the volume.
    const bool only_fixed_gas=request.gas_species.empty();
    std::optional<double> probe_volume=only_fixed_gas ? std::nullopt : volume;
    if(only_fixed_gas && volume)trial=standard_pressure;
    const auto start_at_fixed_volume=[&](double temperature) {
        lower=fixed_moles*gas_constant*temperature/pressure;
        if(!(lower>0 && std::isfinite(lower)))fail();
        upper=std::numeric_limits<double>::infinity();
        probe_volume=lower;
    };
    for(unsigned iteration=0;iteration<96;++iteration) {
        budget.checkpoint();
        IdealTPResult solved;
        try {
            solved=solve_free(trial,probe_volume);
        } catch(const TPSingularError&) {
            // Free gas may be absent at the imposed pressure. A neutral
            // FIX still guarantees V >= n_fixed*RT/P. Solve at this
            // lower bound and refine the total pressure with all phases.
            if(iteration || only_fixed_gas || volume ||
               std::count_if(request.element_moles.begin(),request.element_moles.end(),
                   [](double n){return n>0;})!=2 ||
               std::none_of(request.condensed_groups.begin(),request.condensed_groups.end(),
                   [](const auto& group){return group.size()==2;}))throw;
            budget.checkpoint();
            start_at_fixed_volume(request.temperature_K);
            continue;
        }
        auto& state=solved.result;
        auto& props=state.properties;
        const double t=state.temperature_K;
        double v=props.ideal_gas_volume_m3;
        double gas=0;
        for(const auto& amount:state.amounts)if(!amount.condensed)gas+=amount.moles;
        const double n=gas+fixed_moles;
        if(!std::isfinite(n) || !std::isfinite(v) || v<0 || !(n>0))fail();
        if(only_fixed_gas) {
            if(gas!=0 || v!=0)fail();
            v=volume ? *volume : fixed_moles*gas_constant*t/pressure;
            props.ideal_gas_volume_m3=v;
        } else if(!volume && !probe_volume && v==0) {
            // On a saturation plateau small pressure changes can move
            // the entire inventory between phases. Switch to volume.
            start_at_fixed_volume(t);
            continue;
        }
        if(!volume && probe_volume) {
            if(!(v>0))fail();
            const auto residual=state.pressure_Pa+fixed_moles*gas_constant*t/v-pressure;
            if(std::abs(residual)>1e-10*pressure) {
                if(residual>0)lower=*probe_volume;
                else upper=*probe_volume;
                const double next=fixed_moles*gas_constant*t/(pressure-state.pressure_Pa);
                const double middle=std::isfinite(upper) ? lower+(upper-lower)*.5 : lower*2;
                probe_volume=iteration<8 && next>lower && next<upper ? next : middle;
                if(!(lower<*probe_volume && *probe_volume<upper))fail();
                continue;
            }
        } else if(!volume && !only_fixed_gas) {
            const double next=pressure*(gas/n);
            if(!(gas>0) || !(v>0) || std::abs(next-trial)>1e-11*trial) {
                if(trial>next)upper=trial;
                else lower=trial;
                const auto midpoint=lower+(upper-lower)*.5;
                trial=iteration<8 && next>lower && next<upper ? next : midpoint;
                if(!(lower<trial && trial<upper))fail();
                continue;
            }
        }
        if(!(only_fixed_gas || gas>0) || !(v>0) || !std::isfinite(v) || n==gas ||
           (volume && std::abs(std::log(v)-std::log(*volume))>1e-10))fail();
        const double log_rt_v=std::log(gas_constant)+std::log(t)-std::log(v);
        const double log_pressure=std::log(n)+log_rt_v;
        const double actual=volume ? std::exp(log_pressure) : pressure;
        if(!(actual>0) || !std::isfinite(actual) || !std::isfinite(log_pressure) ||
           std::abs(std::log(actual)-log_pressure)>1e-10 ||
           (!only_fixed_gas && (!(state.pressure_Pa>0) ||
             std::abs(std::log(gas)+log_rt_v-std::log(state.pressure_Pa))>1e-10)))fail();

        // A normal free fraction can become a trace in the final gas.
        // Verify the mobile inventory before the fixed gas can mask it.
        const bool diluted=mark_diluted_mx_traces(state,request,data,n);
        if(diluted) {
            verify_mx_fixed_balance(state,request.element_moles,data,budget);
            double retained=0;
            for(const auto& item:state.amounts)if(!item.condensed)retained+=item.moles;
            if(!(retained>0) ||
               std::abs(std::log(retained)+log_rt_v-std::log(state.pressure_Pa))>1e-10 ||
               std::abs(std::log(retained+fixed_moles)+log_rt_v-std::log(actual))>1e-10)fail();
        }

        // The free entropy is already evaluated at the same partial
        // pressures. Add only the fixed gases, including their mixing term.
        for(const auto& item:fixed) {
            budget.checkpoint();
            if(std::any_of(state.amounts.begin(),state.amounts.end(),[&](const auto& a){return a.name==item.first;}))
                throw TPNumericalError("MX: fixed gas also selected as a free product");
            const auto q=nasa_properties(find_species(data,item.first),t);
            const auto correction=std::log(item.second)+log_rt_v-std::log(standard_pressure);
            props.enthalpy_J+=item.second*q.h_J_mol;
            props.entropy_J_per_K+=item.second*(q.s_J_mol_K-gas_constant*correction);
            props.frozen_heat_capacity_J_per_K+=item.second*q.cp_J_mol_K;
            state.amounts.push_back({item.first,false,item.second});
            solved.phase_indices.push_back(0);
        }
        // Keep the canonical MX order for inverse probes, including
        // states with no free gas. Both arrays describe the same species.
        auto& phases=solved.phase_indices;
        auto& amounts=state.amounts;
        if(phases.size()!=amounts.size())throw std::runtime_error("Invalid MX phase mapping");
        const auto split=phases.end()-fixed.size();
        const auto first=std::find_if(phases.begin(),split,[](auto phase){return phase!=0;});
        std::rotate(amounts.begin()+(first-phases.begin()),amounts.end()-fixed.size(),amounts.end());
        std::rotate(first,split,phases.end());
        props.gibbs_energy_J=props.enthalpy_J-t*props.entropy_J_per_K;
        if(!std::isfinite(props.enthalpy_J) || !std::isfinite(props.entropy_J_per_K) ||
           !std::isfinite(props.gibbs_energy_J) || !std::isfinite(props.frozen_heat_capacity_J_per_K))
            throw TPNumericalError("MX: nonfinite properties with fixed gases");
        state.pressure_Pa=actual;
        if(diluted)verify_mx_trace_properties(state,data,request.element_moles,request.allow_negligible_traces);
        verify_mx_fixed_balance(state,total,data,budget);
        return solved;
    }
    throw TPNumericalError("MX: не удалось подобрать давление свободного газа при FIX.");
}
}
