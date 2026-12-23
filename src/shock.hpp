#pragma once
#include "thermo.hpp"
#include <stdexcept>
namespace ethermo {
// Both validated temperature endpoints failed to bracket the energy root.
struct ShockEnergyUnbracketed : std::runtime_error { using std::runtime_error::runtime_error; };
// A converged, independently checked energy root with v2 > v1.
struct ShockExpansion : std::runtime_error { using std::runtime_error::runtime_error; };
// Element inventory and all extensive properties are on a 1 kg basis.
// PS is interpreted via the Rankine–Hugoniot equations; ASTRA equivalence is unverified.
struct ShockRequest {
    double initial_pressure_Pa{}, initial_enthalpy_J_kg{}, initial_volume_m3_kg{};
    double final_pressure_Pa{}, minimum_K{}, maximum_K{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    bool ionized{};
    const CalculationBudget* budget{};
    bool allow_condensed{}; // Automatic WS segments, using gas volume only.
    bool allow_expansion_edges{}; // Strict automatic WS scan only.
};
struct ShockResult {
    Result tp_result;
    double internal_energy_J_kg{}, hugoniot_residual_J_kg{}, energy_scale_J_kg{};
    double particle_velocity_jump_m_s{}, shock_speed_m_s{};
    std::array<double,2> temperature_bracket_K{};
    unsigned iterations{};
    std::vector<std::string> warnings;
    bool used_condensate_only_probe{};
};
ShockResult solve_shock_ps(const ShockRequest&, const std::vector<Species>&);
// Test seam; callback cannot independently certify phase stability or KKT.
ShockResult solve_shock_ps_with_evaluator(const ShockRequest&, const std::vector<Species>&,
                                         const std::function<Result(double)>&);
}
