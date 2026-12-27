#pragma once

#include "elements.hpp"
#include "calculation_budget.hpp"

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <functional>
#include <optional>
#include <stdexcept>
#include <utility>

namespace ethermo {

// Numerical failure of a validated inner equilibrium iteration; distinct
// from invalid input, malformed data, and failed physical verification.
struct TPNumericalError : std::runtime_error { using std::runtime_error::runtime_error; };
// Recoverable failures of the pure-phase iteration. Other numerical
// errors, in particular failures of final verification, remain fatal.
struct TPPhaseSearchError : TPNumericalError {
    enum class Kind { gas_stability, condensed_stability, singular, stalled };
    Kind kind;
    TPPhaseSearchError(Kind cause, const std::string& message)
        : TPNumericalError(message), kind(cause) {}
};
// The outer phase search refines these failures by type. HP must neither
// skip them as ordinary TP probes nor erase their type inside a bracket.
struct PhaseRefinementError : std::runtime_error { using std::runtime_error::runtime_error; };
// Singular linear system during an ideal equilibrium iteration. This is a
// numerical failure, not a proof that the physical state cannot exist.
struct TPSingularError : PhaseRefinementError { using PhaseRefinementError::PhaseRefinementError; };
// An otherwise converged gas state contains a fraction or amount below
// the normal floating point range. Do not substitute zero for that species.
struct GasFractionUnderflow : std::runtime_error { using std::runtime_error::runtime_error; };

// Preserve the two verified values when a bracket misses its target.
// A trimmed bracket can have different endpoints from the original one.
struct InverseEndpointValues {
    double lower_K,upper_K,lower_SI,upper_SI;
};
struct InverseBracketError : std::runtime_error {
    using std::runtime_error::runtime_error;
    std::optional<InverseEndpointValues> endpoints;
    InverseBracketError(const char* message,InverseEndpointValues values)
        : std::runtime_error(message),endpoints(values) {}
};
// Only a verified target miss permits trying another temperature segment.
struct InverseRootNotBracketed : InverseBracketError { using InverseBracketError::InverseBracketError; };
struct HPEnthalpyBelowRange final : InverseRootNotBracketed { using InverseRootNotBracketed::InverseRootNotBracketed; };
enum class InverseDomain { interval, table_node };
constexpr bool valid_inverse_domain(InverseDomain domain, double lo, double hi) {
    return (domain==InverseDomain::interval && lo<hi) || (domain==InverseDomain::table_node && lo==hi);
}

inline constexpr double gas_constant = 8.31446261815324; // J/(mol K)
inline constexpr double standard_pressure = 100000.0; // Pa
inline constexpr std::array<char, 4> elements{'C', 'H', 'O', 'N'};

enum class IntervalOrigin { source, nosol_constant_cp_extension, astra_polynomial_extension };
struct Interval {
    double minimum_K;
    double maximum_K;
    std::array<double, 9> coefficients;
    IntervalOrigin origin{IntervalOrigin::source};
    // A prepared text fit keeps its original zero-based row. Untagged NASA
    // intervals have lower precedence and retain the last-match convention.
    unsigned astra_row{~0U};
};

struct Species {
    std::string name;
    ElementVector atoms;
    bool condensed;
    std::vector<Interval> intervals;
    // Controlled synthetic data for analytical testing only.
    bool synthetic;
    double synthetic_g_rt;
    std::string reference;
    int charge{};
    // A private condensed fit may be selected at a single boundary only.
    // Keep these values separate from the positive-width search intervals.
    std::vector<Interval> astra_point_fits{};
    // Only the verified sequence of adjacent BAS fits, which can be a
    // subset of the full table. Survives selection and interval clipping.
    std::shared_ptr<const std::vector<Interval>> astra_transition_fits{};
};

struct Properties {
    double cp_J_mol_K;
    double h_J_mol;
    double s_J_mol_K;
    double g_rt;
};

const std::vector<Species>& nasa_species();
// The two additional neutral gases are opt-in only for DOS DEL=N2.
const std::vector<Species>& nasa_species_with_del_n2();
bool is_nasa_catalog(const std::vector<Species>&);
const Species& find_species(const std::vector<Species>& data, const std::string& name);
// Prepared ASTRA fits retain their endpoint selection. NASA9 uses the last match.
const Interval* thermo_interval_at(const Species&, double temperature_K);
bool crosses_thermo_boundary(const Species&, double boundary_K, double minimum_K, double maximum_K);
// Only these exact joins select the upper BAS fit instead of the lower one.
bool astra_transition_join(const Species&,double temperature_K);
// True where the property evaluator reads the adjacent original fits.
bool astra_transition_active(const Species&,double temperature_K);
// First temperatures of each new branch at the verified ASTRA transitions.
std::vector<double> astra_transition_boundaries(const Species&);
// First temperature after the short unblended upper fit, if active.
std::optional<double> astra_upper_fit_limit(const Species&,double temperature_K);
Properties nasa_properties(const Species& species, double temperature_K);

struct Request {
    double temperature_K{};
    double pressure_Pa{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    bool ionized{};
    std::optional<double> volume_m3{}; // TV: pressure_Pa must be zero.
    std::vector<std::pair<std::string,double>> fixed_species{}; // Neutral TP: fixed mol on input basis.
    const CalculationBudget* budget{}; // Optional, caller-owned cooperative stop context.
    bool allow_negligible_traces{}; // Only when a gas contribution is demonstrably negligible.
    bool allow_fixed_condensate_volume{}; // V is occupied by the gas alone, including when a phase is fixed.
    bool allow_forced_zeros{}; // Automatic selection may prove zero amounts by exact elemental balances.
};

struct Amount {
    std::string name;
    bool condensed;
    double moles;
    int charge{};
    unsigned solution_group{}; // 0 for gases or pure phases; 1/2 for DOS MX1/MX2.
    bool trace{}; // A positive amount below the numeric range, distinct from an absent species.
    double log_trace_moles{}; // Natural log for independent charge checks when all carriers are traces.
    // G/(RT) minus the element potentials for an inactive, free condensate.
    // Only available when the equilibrium solver checked this inequality.
    std::optional<double> inactive_phase_margin_rt{};
};

// Extensive properties for the requested amounts; volume excludes condensed phases.
struct MixtureProperties {
    double enthalpy_J{};
    double entropy_J_per_K{};
    double gibbs_energy_J{};
    double frozen_heat_capacity_J_per_K{};
    double ideal_gas_volume_m3{};
};

struct Result {
    double temperature_K;
    double pressure_Pa;
    std::vector<Amount> amounts;
    ElementVector element_residuals_mol;
    double max_kkt_residual;
    unsigned iterations;
    MixtureProperties properties;
    ElementVector input_element_moles{};
    bool ionized{};
    double charge_residual_mol{};
    bool ideal_solution_model{};
    bool gas_only_condensed_volume_ignored{};
};

// Throws std::runtime_error for invalid input, missing data or failed convergence.
Result solve(const Request& request, const std::vector<Species>& data);
// Test seam for deterministic iteration-limit checks; normal solve uses 1000.
Result solve_with_iteration_limit(const Request& request, const std::vector<Species>& data,
                                  unsigned max_iterations);
std::string json(const Result& result);

struct MassInput { std::string component; double kg; };
struct MassComponentInfo {
    std::string component; std::string phase; std::string source;
    double mass_kg{};
    ElementVector elemental_formula{};
    bool mixture{};
    bool user_enthalpy_used{};
};
struct MassResult {
    ElementVector element_moles{};
    double enthalpy_J{};
    std::string enthalpy_provenance;
    std::vector<std::string> warnings;
    std::vector<MassComponentInfo> components;
};
// User-provided compositions and enthalpies: no verified liquid-phase model.
MassResult mass_input(const std::vector<MassInput>& masses, bool use_enthalpies,
                      bool assume_additive_acid);

struct HPRequest {
    double pressure_Pa{};
    double enthalpy_J{};
    double minimum_K{};
    double maximum_K{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    std::string enthalpy_provenance{"user_direct"};
    std::vector<std::string> warnings;
    bool ionized{};
    bool search_bracket{}; // Explicit opt-in; strict endpoint behavior by default.
    std::vector<std::pair<std::string,double>> fixed_species{}; // Neutral species, mol on input basis.
    const CalculationBudget* budget{}; // Optional, caller-owned cooperative stop context.
    bool allow_negligible_traces{};
    bool allow_forced_zeros{};
};
struct HPResult {
    Result tp_result;
    double target_enthalpy_J{};
    double enthalpy_residual_J{};
    double energy_scale_J{};
    std::array<double, 2> temperature_bracket_K{};
    unsigned hp_iterations{};
    std::string enthalpy_provenance;
    std::vector<std::string> warnings;
    std::optional<std::array<double,2>> requested_temperature_bracket_K{};
    std::optional<std::array<double,2>> searched_temperature_bracket_K{};
};
struct HPDataBoundary : std::runtime_error { using std::runtime_error::runtime_error; };
HPResult solve_hp(const HPRequest& request, const std::vector<Species>& data);
HPResult solve_hp_segment(const HPRequest&,const std::vector<Species>&,InverseDomain);
// Test-only seam: callback returns a TP result, exceptions propagate; cap is explicit.
HPResult solve_hp_with_evaluator(const HPRequest& request, const std::vector<Species>& data,
                                 const std::function<Result(double)>& evaluator, unsigned max_iterations,
                                 InverseDomain domain=InverseDomain::interval);
std::string json(const HPResult& result);

struct UVRequest {
    double volume_m3{}, internal_energy_J{}, minimum_K{}, maximum_K{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    bool ionized{};
    std::vector<std::pair<std::string,double>> fixed_species{}; // Neutral fixed species, mol on input basis.
    const CalculationBudget* budget{}; // Optional, caller-owned cooperative stop context.
    bool allow_negligible_traces{};
    bool allow_fixed_condensate_volume{};
    bool allow_forced_zeros{};
};
struct UVResult {
    Result tv_result;
    double target_internal_energy_J{}, internal_energy_residual_J{}, energy_scale_J{};
    std::array<double,2> temperature_bracket_K{};
    unsigned uv_iterations{};
    std::vector<std::string> warnings;
};
UVResult solve_uv(const UVRequest& request,const std::vector<Species>& data);
// Share the gas-volume approximation across segments, including a verified
// miss on a colder interval before the selected gas-only root.
struct UVVolumeProbes {
    bool condensed{};
    void report(UVResult&) const;
};
UVResult solve_uv_segment(const UVRequest&,const std::vector<Species>&,InverseDomain,UVVolumeProbes* probes=nullptr);
// Test seam for independently controlled TV results and iteration caps.
UVResult solve_uv_with_evaluator(const UVRequest& request,const std::vector<Species>& data,
                                 const std::function<Result(double)>& evaluator,unsigned max_iterations);
std::string json(const UVResult& result);

enum class SeriesAxis { tp_temperature, tp_pressure, hp_pressure };
struct SeriesRequest {
    SeriesAxis axis;
    double start{}, end{};
    unsigned count{};
    Request tp;
    HPRequest hp;
};
struct PhaseAmount {
    std::string name;
    double amount_mol{};
    std::string presence;
};
struct AnalysisPoint {
    unsigned index{};
    double axis_value{};
    ElementVector element_moles{};
    std::vector<std::string> candidates;
    std::optional<Result> tp_result;
    std::optional<HPResult> hp_result;
    std::string error;
    double gas_total_mol{};
    std::vector<Amount> gas_species;
    std::vector<PhaseAmount> phases;
};
struct AnalysisResult {
    std::string status;
    std::vector<AnalysisPoint> points;
};
struct BinaryMapRequest {
    ElementVector component_a_atom_mol{};
    ElementVector component_b_atom_mol{};
    double temperature_K{}, pressure_Pa{};
    std::vector<std::string> candidates;
    double start{}, end{};
    unsigned count{};
    double phase_threshold_mol{};
};
// Invalid global inputs throw; numerical/thermodynamic failures are per-point.
AnalysisResult calculate_series(const SeriesRequest& request, const std::vector<Species>& data);
AnalysisResult calculate_binary_map(const BinaryMapRequest& request, const std::vector<Species>& data);

} // namespace ethermo
