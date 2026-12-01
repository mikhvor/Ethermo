#pragma once

#include <array>
#include <map>
#include <string>
#include <vector>
#include <functional>
#include <optional>

namespace ethermo {

inline constexpr double gas_constant = 8.31446261815324; // J/(mol K)
inline constexpr double standard_pressure = 100000.0; // Pa
inline constexpr std::array<char, 4> elements{'C', 'H', 'O', 'N'};

struct Interval {
    double minimum_K;
    double maximum_K;
    std::array<double, 9> coefficients;
};

struct Species {
    std::string name;
    std::array<double, 4> atoms;
    bool condensed;
    std::vector<Interval> intervals;
    // Controlled synthetic data for analytical testing only.
    bool synthetic;
    double synthetic_g_rt;
    std::string reference;
};

struct Properties {
    double cp_J_mol_K;
    double h_J_mol;
    double s_J_mol_K;
    double g_rt;
};

const std::vector<Species>& nasa_species();
const Species& find_species(const std::vector<Species>& data, const std::string& name);
Properties nasa_properties(const Species& species, double temperature_K);

struct Request {
    double temperature_K{};
    double pressure_Pa{};
    std::array<double, 4> element_moles{};
    std::vector<std::string> candidates;
};

struct Amount {
    std::string name;
    bool condensed;
    double moles;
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
    std::array<double, 4> element_residuals_mol;
    double max_kkt_residual;
    unsigned iterations;
    MixtureProperties properties;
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
    std::array<double, 4> elemental_formula{};
    bool mixture{};
    bool user_enthalpy_used{};
};
struct MassResult {
    std::array<double, 4> element_moles{};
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
    std::array<double, 4> element_moles{};
    std::vector<std::string> candidates;
    std::string enthalpy_provenance{"user_direct"};
    std::vector<std::string> warnings;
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
};
HPResult solve_hp(const HPRequest& request, const std::vector<Species>& data);
// Test-only seam: callback returns a TP result, exceptions propagate; cap is explicit.
HPResult solve_hp_with_evaluator(const HPRequest& request, const std::vector<Species>& data,
                                 const std::function<Result(double)>& evaluator, unsigned max_iterations);
std::string json(const HPResult& result);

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
    std::array<double, 4> element_moles{};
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
    std::array<double, 4> component_a_atom_mol{};
    std::array<double, 4> component_b_atom_mol{};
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
