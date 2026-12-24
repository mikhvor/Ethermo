#pragma once
#include "trace_probes.hpp"
#include <algorithm>
#include <utility>

namespace ethermo::detail {
// Free gases alone may fall below the normal range. Preserve the
// logarithm and certify stationarity before rounding the amount to zero.
struct MXGasTraces {
    std::vector<std::pair<size_t,double>> entries;
    void record(size_t index,double log_moles,double station,double& kkt) {
        if(!std::isfinite(log_moles) || !std::isfinite(station) || std::abs(station)>1e-9)
            throw TPNumericalError("MX trace stationarity failed");
        kkt=std::max(kkt,std::abs(station));
        entries.emplace_back(index,log_moles);
    }
    void mark(Result& state) const {
        for(const auto& [index,log_moles]:entries) {
            auto& item=state.amounts.at(index);
            item.trace=true;
            item.log_trace_moles=log_moles;
        }
    }
};

// Check the omitted contributions again after any pinned gas or
// condensate changes the gas fraction, pressure or number of species.
inline void verify_mx_trace_properties(const Result& state,const std::vector<Species>& data,
                                       const ElementVector& feed,bool allowed) {
    double gas=0,electrons=0;
    bool traces=false,ions=false;
    for(const auto& item:state.amounts) {
        if(!item.condensed)gas+=item.moles;
        if(item.name=="e-")electrons=item.moles;
        if(item.charge && item.moles>0)ions=true;
        traces|=item.trace;
    }
    if(!traces)return;
    verify_gas_traces(state,gas,allowed);
    const double limit=std::log(std::numeric_limits<double>::epsilon()/state.amounts.size());
    const double correction=std::log(state.pressure_Pa)-std::log(standard_pressure)-std::log(gas);
    for(const auto& item:state.amounts)if(item.trace) {
        const auto below=[&](double factor,double reference=1.) {
            return std::isfinite(factor) && std::isfinite(reference) &&
                reference>=std::numeric_limits<double>::min() &&
                (!factor || item.log_trace_moles+std::log(std::abs(factor))<limit+std::log(reference));
        };
        const auto& row=find_species(data,item.name);
        for(size_t j=0;j<element_count;++j)
            if(row.atoms[j] && !below(row.atoms[j],feed[j]))
                throw TPNumericalError("MX trace element contribution: "+item.name);
        if(ions && item.charge && !below(item.charge,electrons))
            throw TPNumericalError("MX trace charge contribution: "+item.name);
        const auto p=nasa_properties(row,state.temperature_K);
        const double entropy=p.s_J_mol_K-gas_constant*(item.log_trace_moles+correction);
        if(!below(p.h_J_mol) || !below(p.cp_J_mol_K) || !below(entropy) || !below(entropy*state.temperature_K))
            throw TPNumericalError("MX trace property contribution: "+item.name);
    }
}
} // namespace ethermo::detail
