#pragma once

#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ethermo::detail {

// At fixed pressure the TP solver can certify that a pure element is
// entirely condensed. The reported volume refers only to the absent gas.
inline bool pure_element_condensate(const Result& state,const ElementVector& inventory) {
    if(state.ionized || state.ideal_solution_model || state.properties.ideal_gas_volume_m3!=0 ||
       std::count_if(inventory.begin(),inventory.end(),[](double n){return n>0;})!=1)return false;
    bool solid=false;
    for(const auto& a:state.amounts) {
        if(a.moles==0)continue;
        if(!a.condensed || a.charge || a.solution_group || !std::isfinite(a.moles) || a.moles<0 || solid)return false;
        solid=true;
    }
    return solid;
}

// Independently reconstruct the extensive entropy of an equilibrium probe.
// The mixing and partial-pressure terms belong only to the gas. Each pure
// condensed phase contributes its tabulated standard entropy at this T.
struct EntropyBalance {
    double total{}, absolute{};
    bool condensed{};
};

template<class Lookup>
EntropyBalance entropy_balance(const Result& state,double gas_moles,Lookup lookup) {
    if(state.ideal_solution_model || !std::isfinite(gas_moles) || gas_moles<0 ||
       (gas_moles==0 && !pure_element_condensate(state,state.input_element_moles)) ||
       !std::isfinite(state.pressure_Pa) || state.pressure_Pa<=0)
        throw std::runtime_error("Invalid gas or condensed phase in entropy balance");
    EntropyBalance sum;
    for(const auto& amount:state.amounts) {
        if(amount.moles==0)continue;
        const auto& species=lookup(amount.name);
        if(amount.moles<0 || amount.solution_group || species.condensed!=amount.condensed ||
           (amount.condensed && (amount.charge || species.charge)))
            throw std::runtime_error("Invalid phase in entropy balance");
        double molar=nasa_properties(species,state.temperature_K).s_J_mol_K;
        if(amount.condensed)sum.condensed=true;
        else molar-=gas_constant*(std::log(amount.moles)-std::log(gas_moles)+
                                  std::log(state.pressure_Pa)-std::log(standard_pressure));
        const double part=amount.moles*molar;
        if(!std::isfinite(part))throw std::runtime_error("Non-finite entropy contribution");
        sum.total+=part;
        sum.absolute+=std::abs(part);
    }
    return sum;
}

} // namespace ethermo::detail
