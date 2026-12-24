#pragma once
#include "ideal_equilibrium.hpp"
#include <functional>
namespace ethermo {
// Validate a species' entire NASA9 search interval before any local narrowing.
void validate_ion_mx_species_range(const Species&, double minimum_K, double maximum_K);
// The caller must establish complete temperature coverage and unchanged phase
// identities over the bracket and supply the trusted solve_ion_ideal_tp evaluator.
// This helper checks NASA coverage, phase metadata, balances and H/S independently;
// it cannot prove global stability, continuity or uniqueness between probes.
enum class IonMXProperty { enthalpy, entropy };
struct IonMXInverseRequest {
 double pressure_Pa{}, target{}, minimum_K{}, maximum_K{};
 ElementVector element_moles{};
 std::vector<std::string> candidates;
 const CalculationBudget* budget{};
 bool allow_negligible_traces{};
 bool refine_entropy{};
};
struct IonMXInverseResult {
 Result tp_result;
 double target{}, residual{}, scale{};
 std::array<double,2> temperature_bracket_K{};
 unsigned iterations{};
 std::vector<std::string> warnings;
};
IonMXInverseResult solve_ion_mx_inverse(const IonMXInverseRequest&, IonMXProperty,
 const std::vector<Species>&, const std::vector<std::string>& gas,
 const std::vector<std::vector<std::string>>& groups, const std::vector<unsigned>& group_ids,
 const std::function<IdealTPResult(double)>& trusted_evaluator, unsigned max_iterations,
 InverseDomain domain=InverseDomain::interval);
}
