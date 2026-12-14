#pragma once

#include "thermo.hpp"

namespace ethermo::detail {

// Inputs already checked for compatibility and evaluated at the requested T.
// A missing result leaves the gas-phase solver in charge of the calculation.
struct PhaseCandidates {
    const std::vector<const Species*>& species;
    const std::vector<double>& g_rt;
};
std::optional<Result> try_condensed_tp(const Request&,const std::vector<int>& active,
                                       PhaseCandidates gases,PhaseCandidates solids,
                                       unsigned max_iterations);

// Used by inverse solvers to reject nonunique distributions of pure phases.
bool independent_condensates(const std::vector<const Species*>& phases,const ElementVector& inventory);

} // namespace ethermo::detail
