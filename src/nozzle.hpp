#pragma once
#include "ps.hpp"
#include "pure_ps.hpp"
namespace ethermo {
// A verified phase or polynomial boundary on one requested path.
// This does not cover numerical failures, cancellation or timeouts.
struct NozzlePhaseLimit final : std::runtime_error { using std::runtime_error::runtime_error; };
// Gas-only equilibrium expansion for a specified exit pressure. This does not
// model the throat, frozen flow, delayed crystallization, or condensed volume.
struct NozzleRequest {
    Request chamber;
    double exit_pressure_Pa{}, minimum_K{}, maximum_K{}, basis_kg{};
    const CalculationBudget* budget{};
    bool allow_local_ps_fallback{}; // Explicit opt-in; pressure scans remain strict.
    LocalPSTrace* local_ps_trace{}; // Caller-owned; used only while solving.
    bool refine_temperature_edge{}; // Probe within the same bounds after a cold prefix.
    bool refine_entropy{}; // Tighten P,S during a refined throat search.
    bool split_nasa_6000{}; // Equilibrium gas nozzle, with a verified join error.
    // Numeric PA with known inlet T. The path still reaches maximum_K.
    std::optional<double> exit_maximum_K;
    // NoSol Noion P,I only. The caller collects retries across all throat
    // probes and verifies the path to each selected section before output.
    bool* nosol_tp_retry{};
};
bool nozzle_nasa_6000_join(const Request& chamber,const std::vector<Species>& data,
                          double minimum_K,double maximum_K);
struct NozzleTemperatureAmbiguity final : std::runtime_error {
    using std::runtime_error::runtime_error;
    NozzleTemperatureAmbiguity(double pressure_Pa,double low_K,double high_K);
};
struct NozzlePurePSLocalTrace {
    std::array<double,2> requested_temperature_K{};
    std::array<double,2> local_temperature_K{};
    std::vector<PurePSLocalProbe> probes;
};
struct NozzlePostLocalFailure : std::runtime_error {
    NozzlePurePSLocalTrace trace;
    NozzlePostLocalFailure(const std::string& reason,NozzlePurePSLocalTrace value)
        : std::runtime_error(reason),trace(std::move(value)) {}
};
struct NozzleResult {
    Result chamber;
    PSResult exit;
    double velocity_m_s{}, mass_flux_kg_m2_s{}, specific_area_m2_s_kg{};
    double vacuum_velocity_m_s{}, vacuum_isp_s{};
    std::vector<std::string> warnings;
    std::optional<NozzlePurePSLocalTrace> pure_ps_local;
};
// Recomputes gas H/S/V, charge and elemental balances; the KKT residual is
// trusted from the built-in solver, so this cannot authenticate forged Result.
double verify_nozzle_equilibrium(const Result&,const Request&,const std::vector<Species>&,const CalculationBudget*);
NozzleResult solve_nozzle(const NozzleRequest&,const std::vector<Species>&);
}
