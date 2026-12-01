#pragma once

#include <array>
#include <map>
#include <string>
#include <vector>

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

} // namespace ethermo
