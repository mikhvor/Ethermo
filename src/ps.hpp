#pragma once
#include "thermo.hpp"
namespace ethermo {
// Verified endpoint entropies increase and both exceed the requested entropy.
struct PSEntropyBelowRange final : InverseBracketError { using InverseBracketError::InverseBracketError; };
struct PSFitDiscontinuity final : std::runtime_error {
    std::string species;
    double temperature_K;
    bool enthalpy,entropy;
    PSFitDiscontinuity(const std::string& name,double t,bool h,bool s)
        : std::runtime_error("P,S bracket crosses discontinuous thermodynamic data: "+name),
          species(name),temperature_K(t),enthalpy(h),entropy(s) {}
};
struct PSRequest {
    double pressure_Pa{}, entropy_J_per_K{}, minimum_K{}, maximum_K{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    bool ionized{};
    std::vector<std::pair<std::string,double>> fixed_species;
    const CalculationBudget* budget{};
    bool allow_condensed{}; // Zero gas requires independent pure neutral phases without FIX.
    bool allow_negligible_traces{};
    bool allow_forced_zeros{};
    bool refine_entropy{}; // Tighter root tolerance for small nozzle enthalpy drops.
    bool strict_endpoints{}; // A user limit can separate two nearby nozzle roots.
};
struct PSResult {
    Result tp_result;
    double target_entropy_J_per_K{}, entropy_residual_J_per_K{}, entropy_scale_J_per_K{};
    std::array<double,2> temperature_bracket_K{};
    unsigned iterations{};
    std::vector<std::string> warnings;
};
// Uses the same NASA coverage and continuity checks as P,S, including
// candidate phases whose amounts happen to be zero at sampled endpoints.
void validate_ps_species_intervals(const Species&,double minimum_K,double maximum_K);
// Gas-only by default. Ordinary DOS jobs may include pure condensed phases.
// Volume always refers to the ideal gas. Input entropy reference must match.
PSResult solve_ps(const PSRequest&, const std::vector<Species>&);
PSResult solve_ps_segment(const PSRequest&,const std::vector<Species>&,InverseDomain);
// Test/internal seam for a trusted built-in solver. Every probe uses evaluator.
// An untrusted evaluator can forge KKT residuals; it is not independently
// authenticated and must not be used to certify equilibrium.
PSResult solve_ps_with_evaluator(const PSRequest&, const std::vector<Species>&,
                                 const std::function<Result(double)>& evaluator, unsigned max_iterations);
}
