#pragma once
#include "thermo.hpp"
#include <cmath>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <sstream>

namespace ethermo::detail {

// Equilibrium checks the elemental carriers and thermodynamic contributions.
// A flow verifier must also reject a spurious trace marker on a resolved
// amount, an omitted phase or a species without a finite logarithm.
inline void verify_gas_traces(const Result& state,double gas_moles,bool allowed) {
    for(const auto& item:state.amounts)if(item.trace) {
        if(!allowed || item.condensed || item.moles!=0 || (!state.ionized && item.charge) ||
           !std::isfinite(item.log_trace_moles) || !(gas_moles>0) || !std::isfinite(gas_moles))
            throw std::runtime_error("Invalid gas trace: "+item.name);
        const double log_fraction=item.log_trace_moles-std::log(gas_moles);
        const double limit=std::log(std::numeric_limits<double>::epsilon()/state.amounts.size());
        const double normal=std::log(std::numeric_limits<double>::min());
        if(!std::isfinite(log_fraction) || item.log_trace_moles>=limit || log_fraction>=limit ||
           (item.log_trace_moles>=normal && log_fraction>=normal))
            throw std::runtime_error("Gas trace is not negligible: "+item.name);
    }
}

inline std::string trace_names(const Result& state) {
    std::string names;
    for(const auto& item:state.amounts)if(item.trace) {
        if(!names.empty())names+=", ";
        names+=item.name;
    }
    return names;
}

// Keep one example per search, even if the final amounts are representable.
// This avoids one repeated diagnostic for every bisection probe.
class TraceProbes {
    std::string first;
public:
    void observe(const Result& state) {
        if(!first.empty())return;
        const auto names=trace_names(state);
        if(names.empty())return;
        std::ostringstream message;
        message<<"В ходе поиска при "<<std::setprecision(12)<<state.temperature_K
               <<" К обнаружены следы "<<names<<". Их вклад в балансы и свойства смеси пренебрежимо мал.";
        first=message.str();
    }
    void report(std::vector<std::string>& warnings,const Result& solution) const {
        if(!first.empty() && trace_names(solution).empty())warnings.push_back(first);
    }
};
} // namespace ethermo::detail
