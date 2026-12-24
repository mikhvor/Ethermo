#pragma once
#include "mx_saturation.hpp"
#include <array>
#include <optional>

namespace ethermo::detail {

// At a specified ideal mole fraction x, the condensed member has
// g/(RT) = g0/(RT) + log(x). A pure-phase calculation with these two
// activities keeps the independent vapor balances even when the joint
// gas/solution Newton matrix is singular. Only a self-consistent pair of
// positive amounts can certify an active binary solution.
template<class SolvePure>
std::optional<IdealTPResult> binary_activity_retry(const IdealTPRequest& input,
        const std::vector<Species>& data,bool ionized,std::optional<double> volume,SolvePure solve_pure) {
    if(input.gas_species.empty())return {};
    auto pure=input;
    pure.condensed_groups.clear();
    std::vector<Species> trial;
    for(const auto& name:input.gas_species)trial.push_back(find_species(data,name));
    size_t first=0;
    for(const auto& group:input.condensed_groups) {
        if(input.budget)input.budget->checkpoint();
        if(group.size()==2 && !first)first=trial.size();
        else if(group.size()!=1)return {};
        for(const auto& name:group) {
            pure.condensed_groups.push_back({name});
            trial.push_back(find_species(data,name));
        }
    }
    if(!first || pure.condensed_groups.size()>199)return {};
    std::vector<const Species*> ordered;
    for(const auto& sp:trial)ordered.push_back(&sp);
    std::vector<int> active;
    for(size_t e=0;e<element_count;++e)if(input.element_moles[e]>0)active.push_back(static_cast<int>(e));
    if(active.size()<3 || !independent_condensates({ordered[first],ordered[first+1]},input.element_moles))return {};

    const double t=input.temperature_K;
    std::array<double,2> capacity{INFINITY,INFINITY};
    std::array<Properties,2> original;
    for(size_t i=0;i<2;++i) {
        const auto& member=trial[first+i];
        if(member.synthetic || member.astra_transition_fits || !member.astra_point_fits.empty() ||
           std::count_if(member.atoms.begin(),member.atoms.end(),[](double v){return v>0;})<2)return {};
        original[i]=nasa_properties(member,t);
        for(int e:active)if(member.atoms[e]>0)
            capacity[i]=std::min(capacity[i],input.element_moles[e]/member.atoms[e]);
        if(!std::isfinite(capacity[i]) || !(capacity[i]>0))return {};
    }

    double ratio=std::log(capacity[0])-std::log(capacity[1]);
    double lo=-INFINITY,hi=INFINITY,previous=0,previous_error=0;
    unsigned iterations=0;
    for(unsigned attempt=0;attempt<32 && iterations<12000;++attempt) {
        if(input.budget)input.budget->checkpoint();
        const double tail=std::log1p(std::exp(-std::abs(ratio)));
        const double log_x[]={std::min(0.,ratio)-tail,-std::max(0.,ratio)-tail};
        // Shift only the entropy constant of the two private copies.
        // This includes mixing once, without changing enthalpy or Cp.
        for(size_t i=0;i<2;++i) {
            auto& sp=trial[first+i];
            const auto& source=find_species(data,sp.name);
            for(size_t j=0;j<sp.intervals.size();++j)
                sp.intervals[j].coefficients[8]=source.intervals[j].coefficients[8]-log_x[i];
        }
        auto out=solve_pure(pure,ionized,volume,trial,true);
        auto& state=out.result;
        iterations+=state.iterations;
        const double left=state.amounts.at(first).moles,right=state.amounts.at(first+1).moles;
        if(left==0 && right==0) {
            if(!stable_without_binary(state,first,data,input.budget))return {};
            for(size_t j=first+1;j<out.phase_indices.size();++j)--out.phase_indices[j];
            state.iterations=iterations;
            return out;
        }
        if(left==0 || right==0) {
            if(left==0)hi=ratio;else lo=ratio;
            ratio=std::isfinite(lo) && std::isfinite(hi) ? (lo+hi)*.5 : ratio+(left==0?-2.:2.);
            previous_error=0;
            continue;
        }
        const double residual=std::log(left)-std::log(right)-ratio;
        if(!std::isfinite(residual))return {};
        if(std::abs(residual)<2e-13) {
            std::vector<const Species*> present;
            double gas=0;
            for(size_t j=0;j<state.amounts.size();++j) {
                const auto& amount=state.amounts[j];
                if(!amount.condensed)gas+=amount.moles;
                else if(amount.moles>0)present.push_back(ordered[j]);
            }
            if(!(gas>0) || !independent_condensates(present,input.element_moles))return {};
            // Recheck the chemical-potential shift using the reported
            // fractions and the unmodified properties of each member.
            double shift_error=0;
            for(size_t i=0;i<2;++i) {
                const auto p=nasa_properties(trial[first+i],t);
                const double x=state.amounts[first+i].moles/(left+right);
                if(!(x>=std::numeric_limits<double>::min()))return {};
                const double delta=p.g_rt-original[i].g_rt-std::log(x);
                if(!std::isfinite(delta) || std::abs(delta)>1e-11)return {};
                shift_error=std::max(shift_error,std::abs(delta));
            }
            const auto checked=binary_phase_residual(state,first,data,input.budget);
            if(!checked)return {};
            state.max_kkt_residual=std::max(*checked,state.max_kkt_residual+shift_error);
            if(!(state.max_kkt_residual<=1e-9))return {};
            Request req{t,volume?0.:input.pressure_Pa,input.element_moles,{},ionized,volume};
            req.budget=input.budget;
            check_binary_traces(req,input,active,{},ordered,state,gas);
            for(size_t j=first+1;j<out.phase_indices.size();++j)--out.phase_indices[j];
            state.iterations=iterations;
            return out;
        }
        if(residual>0)lo=ratio;else hi=ratio;
        double step=residual;
        if(previous_error!=0 && previous_error!=residual) {
            const double secant=residual*(ratio-previous)/(previous_error-residual);
            if(secant*residual>0 && std::abs(secant)<std::abs(step))step=secant;
        }
        previous=ratio;
        previous_error=residual;
        ratio+=step;
        if(!(lo<ratio && ratio<hi)) {
            if(!std::isfinite(lo) || !std::isfinite(hi))return {};
            ratio=(lo+hi)*.5;
        }
    }
    return {};
}
} // namespace ethermo::detail
