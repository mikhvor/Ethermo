#pragma once
#include "ideal_equilibrium.hpp"
#include "ps.hpp"
#include <functional>
#include <stdexcept>
namespace ethermo {
// Both independently verified equilibrium probes have different active sets;
// this reports a numerical search limitation, not a phase boundary.
struct PSPhaseMismatch : std::runtime_error { using std::runtime_error::runtime_error; };
// A verified bracket lies entirely above the requested entropy.
struct PSIntervalAboveTarget final : InverseRootNotBracketed { using InverseRootNotBracketed::InverseRootNotBracketed; };
// Validate a species' entire NASA9 search interval before any local narrowing.
void validate_mx_ps_species_range(const Species&, double minimum_K, double maximum_K);
// The evaluator is trusted to execute solve_ideal_tp with these same phases;
// the caller must establish that phase identities remain fixed over the bracket.
// An arbitrary callback cannot certify global phase stability merely by setting
// max_kkt_residual; balances and mixing entropy are independently checked here.
PSResult solve_mx_ps_with_evaluator(const PSRequest&, const std::vector<Species>&,
    const std::vector<std::string>& gas,
    const std::vector<std::vector<std::string>>& groups,
    const std::vector<unsigned>& group_ids,
    const std::function<IdealTPResult(double)>& evaluator, unsigned max_iterations,
    InverseDomain domain=InverseDomain::interval);
}
