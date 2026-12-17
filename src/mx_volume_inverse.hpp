#pragma once
#include "ideal_equilibrium.hpp"
#include "vs.hpp"

namespace ethermo {
// The evaluator must call solve_ideal_tv with the same phases and budget, then
// assign solution_group and ideal_solution_model consistently with group_ids.
// An arbitrary callback can forge KKT values; it cannot certify equilibrium.
// Condensed volume is unknown: V_total is approximated by V_gas, U = H - P V.
// Continuity and phase stability between sampled temperatures are not proven.
UVResult solve_mx_uv_with_evaluator(const UVRequest&, const std::vector<Species>&,
    const std::vector<std::string>& gas, const std::vector<std::vector<std::string>>& groups,
    const std::vector<unsigned>& group_ids, const std::function<IdealTPResult(double)>&,
    unsigned max_iterations, InverseDomain domain=InverseDomain::interval);
VSResult solve_mx_vs_with_evaluator(const VSRequest&, const std::vector<Species>&,
    const std::vector<std::string>& gas, const std::vector<std::vector<std::string>>& groups,
    const std::vector<unsigned>& group_ids, const std::function<IdealTPResult(double)>&,
    unsigned max_iterations, InverseDomain domain=InverseDomain::interval);
}
