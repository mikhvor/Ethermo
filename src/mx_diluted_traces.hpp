#pragma once
#include "fixed_charge_check.hpp"
#include "ideal_equilibrium.hpp"
#include "mx_balance_projection.hpp"

namespace ethermo::detail {

// A free species can have a normal mole fraction in its own gas and
// underflow only after dilution. Use the final gas total as denominator,
// but verify the free inventory before the fixed species are appended.
inline bool mark_diluted_mx_traces(Result& state,const IdealTPRequest& request,
                                   const std::vector<Species>& data,double total_gas) {
    if(!request.allow_negligible_traces)return false;
    if(!(total_gas>0) || !std::isfinite(total_gas))
        throw TPNumericalError("Invalid MX gas amount after dilution");
    const auto diluted=[&](const Amount& a) {
        return !a.condensed && a.moles>0 && a.moles/total_gas<std::numeric_limits<double>::min();
    };
    if(std::none_of(state.amounts.begin(),state.amounts.end(),diluted))return false;

    Request req{state.temperature_K,state.pressure_Pa,request.element_moles,{},state.ionized};
    req.budget=request.budget;
    std::vector<int> active;
    for(size_t e=0;e<element_count;++e)
        if(req.element_moles[e]>0)active.push_back(static_cast<int>(e));
    std::vector<const Species*> ordered;
    ordered.reserve(state.amounts.size());
    double positive=0,negative=0;
    for(auto& a:state.amounts) {
        if(req.budget)req.budget->checkpoint();
        const auto& row=find_species(data,a.name);
        if(row.condensed!=a.condensed || row.charge!=a.charge || (a.charge && !state.ionized))
            throw TPNumericalError("Invalid MX species after dilution");
        ordered.push_back(&row);
        if(diluted(a)) {
            a.log_trace_moles=std::log(a.moles);
            a.moles=0;
            a.trace=true;
        }
        if(a.charge>0)positive+=a.charge*a.moles;
        if(a.charge<0)negative-=a.charge*a.moles;
    }
    MXBalanceProjection{req,active,ordered,request.pinned_feed}.verify_traces(state.amounts);
    if(state.ionized) {
        state.charge_residual_mol=FixedChargeGroup::residual(state.amounts);
        verify_ionized_charge(state,positive,negative,{},true,"MX diluted gas charge balance failed");
    }
    return true;
}
} // namespace ethermo::detail
