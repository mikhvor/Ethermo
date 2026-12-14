#pragma once

#include "condensed_tp.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ethermo::detail {

// At fixed pressure the TP solver can certify a fully condensed state.
// The reported volume refers only to the absent gas.
template<class Lookup>
bool fully_condensed(const Result& state,const ElementVector& inventory,Lookup lookup) {
    if(state.ideal_solution_model || state.properties.ideal_gas_volume_m3!=0 || state.charge_residual_mol!=0)return false;
    std::vector<const Species*> phases;
    bool electron=false,cation=false;
    for(const auto& a:state.amounts) {
        if(a.moles==0) {
            if(a.charge) {
                if(!state.ionized || a.condensed)return false;
                electron|=a.name=="e-" && a.charge==-1;
                cation|=a.charge>0;
            }
            continue;
        }
        if(!a.condensed || a.charge || a.solution_group || !std::isfinite(a.moles) || a.moles<0)return false;
        phases.push_back(&lookup(a.name));
    }
    // At zero gas amount there are no positive charge totals to compare.
    // Still require both carriers in the ionized model and the exact inventory.
    return independent_condensates(phases,inventory) &&
           (!state.ionized || (electron && cation && state.input_element_moles==inventory));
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
       (gas_moles==0 && !fully_condensed(state,state.input_element_moles,lookup)) ||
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
