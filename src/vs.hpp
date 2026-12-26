#pragma once
#include "thermo.hpp"
namespace ethermo {
struct VSRequest {
    double volume_m3{}, entropy_J_per_K{}, minimum_K{}, maximum_K{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    bool ionized{};
    std::vector<std::pair<std::string,double>> fixed_species;
    const CalculationBudget* budget{};
    bool allow_condensed{}; // Pure phases with a positive gas amount.
    bool allow_negligible_traces{};
    bool allow_fixed_condensate_volume{}; // Fixed pure phases additionally require allow_condensed.
    bool allow_forced_zeros{};
};
struct VSResult {
    Result tv_result;
    double target_entropy_J_per_K{}, entropy_residual_J_per_K{}, entropy_scale_J_per_K{};
    std::array<double,2> temperature_bracket_K{};
    unsigned iterations{};
    std::vector<std::string> warnings;
};
// Gas-only by default. Ordinary DOS jobs may include pure condensed phases.
// Volume always refers to the ideal gas. Input entropy reference must match.
VSResult solve_vs(const VSRequest&, const std::vector<Species>&);
VSResult solve_vs_segment(const VSRequest&,const std::vector<Species>&,InverseDomain);
// Test/internal seam for a trusted built-in solver. Every probe uses evaluator.
// An untrusted evaluator can forge KKT residuals; it is not independently
// authenticated and must not be used to certify equilibrium.
VSResult solve_vs_with_evaluator(const VSRequest&, const std::vector<Species>&,
                                 const std::function<Result(double)>& evaluator, unsigned max_iterations);
std::string json(const VSResult&);
}
