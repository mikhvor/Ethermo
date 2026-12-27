#pragma once
#include "nozzle.hpp"
#include "nozzle_temperature.hpp"
#include "nozzle_throat.hpp"
#include <optional>
#include <functional>
#include <map>
#include <string_view>
namespace ethermo {
// The frozen composition includes every phase present at the freeze point.
// Only the gas contributes to volume. Extensive values use the request's mass basis.
struct NozzleAreaGap;
struct FrozenColdLimit : std::runtime_error { using std::runtime_error::runtime_error; };
struct FrozenFitLimit final : FrozenColdLimit { using FrozenColdLimit::FrozenColdLimit; };
using FrozenPressureErrors=std::map<double,std::string>;
struct FrozenFlowOptions {
    bool condensed{}; // Pure condensed phases share the gas velocity.
    bool automatic_bounds{}; // Permit a colder retry within the original time limit.
    FrozenSearch* search{}; // DOS diagnostics, owned by a single point.
    std::vector<NozzleAreaGap>* area_gaps{}; // Opt in to independent DOS area targets.
    FrozenPressureErrors* pressure_errors{}; // Pa, only requested pressure sections.

    // Only set when Tfr is unreachable and the equilibrium fit has
    // a verified discontinuity at the lower end of the search.
    std::string_view equilibrium_fit_limit{};

    // Keep a discontinuity on the way to an outlet local to the requested
    // outlet. Never suppress a failed path to the throat, a numerical
    // error, a cancellation, or a failed internal pressure probe.
    template<class Append>
    void append_pressure(double pressure_Pa,Append append) const {
        try {append();}
        catch(const SaturationPressureGap& e) {
            if(!pressure_errors || e.pressure_Pa!=pressure_Pa)throw;
            pressure_errors->emplace(pressure_Pa,e.what());
        }
        catch(const FrozenFitLimit& e) {
            if(!pressure_errors)throw;
            pressure_errors->emplace(pressure_Pa,e.what());
        }
        catch(const PSEntropyBelowRange&) {
            if(!pressure_errors || equilibrium_fit_limit.empty())throw;
            pressure_errors->emplace(pressure_Pa,equilibrium_fit_limit);
        }
    }
};
// At an exact phase boundary the colder side need not include an
// inactive condensate whose first data point is the chamber itself.
bool select_frozen_cooling_phases(Request&,const Result&,const std::vector<Species>&);
struct FrozenNozzleState {
    double temperature_K{}, pressure_Pa{};
    std::vector<Amount> amounts;
    double enthalpy_J{}, entropy_J_per_K{}, ideal_gas_volume_m3{};
};
struct FrozenNozzleResult {
    Result chamber;
    FrozenNozzleState exit;
    double entropy_residual_J_per_K{}, velocity_m_s{}, mass_flux_kg_m2_s{}, specific_area_m2_s_kg{};
    double vacuum_velocity_m_s{}, vacuum_isp_s{};
    std::array<double,2> temperature_bracket_K{};
    unsigned iterations{};
    std::vector<std::string> warnings;
    bool expanded_bounds{};
};
// Equilibrium chamber, composition frozen immediately in the chamber.
// The exit is not equilibrium and no exit KKT condition is asserted.
FrozenNozzleResult solve_nozzle_frozen_chamber(const NozzleRequest&,const std::vector<Species>&,FrozenFlowOptions = {});
struct FrozenTemperatureSection {
    std::optional<NozzleResult> equilibrium;
    std::optional<FrozenNozzleResult> frozen;
};
struct FreezeTemperaturePoint {
    Result chamber;
    Result state;
    double entropy_residual_J_per_K{};
};
struct FrozenTemperatureSections {
    std::optional<FreezeTemperaturePoint> freeze_point;
    std::optional<std::array<double,2>> pressure_bracket_Pa;
    std::vector<FrozenTemperatureSection> sections;
    std::vector<std::string> warnings;
};
// Freeze at Tfr along the equilibrium isentrope. Computes all reference
// states internally and preserves the caller's pressure order.
FrozenTemperatureSections solve_nozzle_frozen_temperature(const NozzleRequest&,double,const std::vector<double>&,const std::vector<Species>&,FrozenFlowOptions = {});
// Test seam for a descending pressure scan; not a physical validator.
std::optional<std::array<double,2>> frozen_temperature_scan_for_test(double,double,const std::vector<double>&,const std::function<double(double)>&);
enum class FrozenThroatTargetKind { pressure_Pa, area_ratio };
struct FrozenThroatTarget { FrozenThroatTargetKind kind; double value; };
struct FrozenThroatSection {
    std::optional<FrozenNozzleResult> frozen; // nullopt denotes the equilibrium throat
    std::optional<double> requested_area_ratio, actual_area_ratio;
    std::optional<std::array<double,2>> pressure_bracket_Pa;
    std::vector<std::string> warnings;
};
struct FrozenThroatSections { NozzleThroatResult throat; std::vector<FrozenThroatSection> sections; };
// Recomputes the throat internally. Numeric pressures must be below chamber
// pressure and distinguishable from the throat; area ratio 1 returns the
// equilibrium throat, not a frozen state.
// A gas-only estimate may need a full equilibrium check before freezing.
using GasThroatCheck=std::function<void(const NozzleResult&,double&)>;
FrozenThroatSections solve_nozzle_frozen_throat_sections(const NozzleRequest&,const std::vector<FrozenThroatTarget>&,
        const std::vector<Species>&,FrozenFlowOptions = {},const GasThroatCheck& = {});
struct FrozenTfrCriticalSection {
    std::optional<NozzleResult> equilibrium;
    std::optional<FrozenNozzleResult> frozen;
    std::optional<double> requested_area_ratio, actual_area_ratio;
    std::optional<std::array<double,2>> pressure_bracket_Pa;
    std::vector<std::string> warnings;
};
struct FrozenTfrCriticalResult {
    FrozenTfrCriticalSection throat;
    std::optional<double> sound_speed_m_s;
    std::optional<ThroatSoundLimits> sound_limits;
    double reference_enthalpy_J{};
    std::array<double,2> search_pressure_bracket_Pa{};
    std::optional<FreezeTemperaturePoint> freeze_point;
    std::optional<std::array<double,2>> freeze_pressure_bracket_Pa;
    std::vector<FrozenTfrCriticalSection> sections;
    std::vector<std::string> warnings;
};
// Approximation inferred from ASTRA examples: the reference enthalpy comes
// from an equilibrium throat; a frozen critical state is found at that H.
// This does not claim a sonic state, a flow maximum, or exact ASTRA semantics.
FrozenTfrCriticalResult solve_nozzle_frozen_tfr_critical(const NozzleRequest&, double, const std::vector<FrozenThroatTarget>&, const std::vector<Species>&,FrozenFlowOptions = {});
// Test seam for the sampled no-freeze guard, not a physical validator.
void frozen_tfr_equilibrium_guard_for_test(double,double,double,double);
// Test seam for the per-species relative comparison; not a physical validator.
bool frozen_throat_amounts_match_for_test(double,double);
// Test seam for rejecting an equilibrium exit below the freeze temperature.
void frozen_tfr_exit_temperature_guard_for_test(double temperature_K,double tfr_K);
// Test seam for the discrete residual scan; null entries denote failed probes.
std::array<std::size_t,2> frozen_throat_bracket_for_test(const std::vector<std::optional<double>>&);
}
