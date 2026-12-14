#pragma once
#include "thermo.hpp"
#include <iomanip>
#include <sstream>

namespace ethermo::detail {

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
