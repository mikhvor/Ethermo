#pragma once
#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ethermo::detail {
using FixedGases = std::vector<std::pair<std::string,double>>;

inline bool is_fixed_gas(const FixedGases& fixed,const std::string& name) {
    return std::any_of(fixed.begin(),fixed.end(),[&](const auto& pair){return pair.first==name;});
}

// Equilibrium candidates are free species. Temperature coverage, pressure
// bounds and independent state checks must also account for the fixed gas.
inline std::vector<std::string> flow_products(const std::vector<std::string>& candidates,
        const FixedGases& fixed,const std::vector<Species>& data) {
    auto names=candidates;
    for(const auto& [name,moles]:fixed) {
        const auto& row=find_species(data,name);
        if(row.condensed || row.charge || row.synthetic || !std::isfinite(moles) || moles<=0)
            throw std::runtime_error("FIX: требуется положительное количество нейтрального газа "+name+".");
        if(std::find(names.begin(),names.end(),name)!=names.end())
            throw std::runtime_error("FIX: газ "+name+" повторно указан в списке продуктов.");
        names.push_back(name);
    }
    return names;
}

inline void verify_flow_fixed(const FixedGases& fixed,const Result& state) {
    for(const auto& [name,moles]:fixed) {
        const auto found=std::find_if(state.amounts.begin(),state.amounts.end(),
                                      [&](const auto& amount){return amount.name==name;});
        if(found==state.amounts.end() || found->moles!=moles || found->trace ||
           found->condensed || found->charge || found->solution_group)
            throw std::runtime_error("FIX: не подтверждено заданное количество газа "+name+".");
    }
}
}
