#pragma once
#include "ideal_equilibrium.hpp"
#include <array>
#include <optional>
namespace ethermo {
// Experimental binary activity correction inferred from limited ASTRA cases.
// It does not establish a Gibbs minimum, phase stability, unique equilibrium,
// the ASTRA activation rule, or thermodynamic consistency. Coefficients must already be in SI
// convention (kJ/mol and kJ/(mol K)); the input catalog is never modified.
struct EmpiricalMXRequest {
    double temperature_K{};
    std::optional<double> pressure_Pa, volume_m3; // exactly one
    ElementVector element_moles{};
    std::vector<std::string> gas_species;
    std::array<std::string,2> solution_species;
    std::vector<std::string> pure_condensed_species;
    std::array<std::array<double,4>,2> coefficients{}; // a,b,c,d
    const CalculationBudget* budget{};
};
namespace detail {
bool empirical_sodium_potassium(const EmpiricalMXRequest&,const std::vector<Species>&);
}
// Extensive quantities on the request's element-mole basis; in DOS the
// basis is one kilogram, so these are J/kg and J/(kg K). These are empirical
// estimates, not verified ASTRA properties or a thermodynamic potential.
struct EmpiricalMXEstimatedHS { double enthalpy_J{}, entropy_J_per_K{}; };
struct EmpiricalMXResult {
    double temperature_K{}, pressure_Pa{}, gas_volume_m3{};
    bool gas_only{}; // sampled gas-only composition; phase stability unproven
    std::vector<Amount> amounts;
    std::vector<std::size_t> phase_indices; // gas 0, MX 1, pure phases 2+
    ElementVector element_residuals_mol{};
    double eos_residual_relative{};
    std::optional<double> fixed_point_residual;
    std::optional<std::array<double,2>> correction_J_mol, correction_residual_J_mol;
    // Applied correction versus correction recomputed from actual final amounts.
    std::optional<std::array<double,2>> activity_fixed_point_residual_RT;
    std::vector<std::array<double,2>> candidate_brackets;
    unsigned composition_evaluations{};
    std::optional<std::array<double,2>> sampled_composition_bounds;
    unsigned unavailable_composition_probes{};
    std::optional<EmpiricalMXEstimatedHS> estimated_hs;
    std::string estimated_hs_unavailable_reason;
    std::vector<std::string> warnings;
};
EmpiricalMXResult solve_empirical_mx(const EmpiricalMXRequest&,const std::vector<Species>&);
}
