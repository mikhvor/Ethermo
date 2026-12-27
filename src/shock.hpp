#pragma once
#include "thermo.hpp"
#include <stdexcept>
namespace ethermo {
namespace detail { class TraceProbes; }
// Both validated temperature endpoints failed to bracket the energy root.
struct ShockEnergyUnbracketed : std::runtime_error {
    using std::runtime_error::runtime_error;
    enum class Sign { unknown, positive, negative };
    Sign sign{Sign::unknown};
    ShockEnergyUnbracketed(double low, double high)
        : std::runtime_error("Shock energy root is not bracketed"),
          sign(low>0 && high>0 ? Sign::positive : low<0 && high<0 ? Sign::negative : Sign::unknown) {}
};
// A table boundary needs separate checks on each side.
struct ShockFitDiscontinuity : std::runtime_error { using std::runtime_error::runtime_error; };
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
    bool allow_condensed{}; // Automatic shock segments, using gas volume only.
    bool allow_expansion_edges{}; // Strict automatic WS scan only.
    bool allow_expansion_state{}; // PS diagnostic only. Never used to solve WS.
    bool check_boundary{}; // Evaluate one temperature instead of a bracket.
    bool require_complete_gases{}; // ENDEND: no missing compatible gas on a segment.
    bool allow_negligible_traces{};
    bool refine_energy_edges{}; // Bounded Incomp END WS with automatic pressure and phases.
    detail::TraceProbes* trace_probes{}; // Caller-owned across the pressure and temperature scans.
    std::vector<std::pair<std::string,double>> fixed_species{}; // Neutral gases, mol/kg behind the front.
};
struct ShockResult {
    Result tp_result;
    double internal_energy_J_kg{}, hugoniot_residual_J_kg{}, energy_scale_J_kg{};
    double particle_velocity_jump_m_s{}, shock_speed_m_s{};
    std::array<double,2> temperature_bracket_K{};
    unsigned iterations{};
    std::vector<std::string> warnings;
    bool used_condensate_only_probe{};
    bool expansion{}; // Both velocities are undefined in this state.
};
ShockResult solve_shock_ps(const ShockRequest&, const std::vector<Species>&);
// Test seam; callback cannot independently certify phase stability or KKT.
ShockResult solve_shock_ps_with_evaluator(const ShockRequest&, const std::vector<Species>&,
                                         const std::function<Result(double)>&);
}
