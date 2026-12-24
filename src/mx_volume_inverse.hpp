#pragma once
#include "ideal_equilibrium.hpp"
#include "vs.hpp"

namespace ethermo {
// A failed bracket still has verified endpoint properties. A caller that
// searches adjacent BAS fits can distinguish a jump from a missing root.
struct MXVolumeBracketMiss : InverseRootNotBracketed {
    double lower_K,lower_value,upper_K,upper_value,target;
    MXVolumeBracketMiss(double lo,double a,double hi,double b,double wanted)
        : InverseRootNotBracketed("MX V inverse root not bracketed"),
          lower_K(lo),lower_value(a),upper_K(hi),upper_value(b),target(wanted) {}
};
// The evaluator must solve V,T with the same charges, phases and budget, then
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
