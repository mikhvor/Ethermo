#pragma once
#include "thermo.hpp"
#include <optional>

namespace ethermo {
struct GridRequest {
    std::array<double, 4> component_a_atom_mol{}, component_b_atom_mol{};
    double pressure_Pa{};
    std::vector<std::string> candidates;
    double x_start{}, x_end{}, t_start_K{}, t_end_K{};
    unsigned x_count{}, t_count{};
    double phase_threshold_mol{};
};
struct GridPoint {
    unsigned index{}, t_index{}, x_index{};
    double temperature_K{}, x{};
    AnalysisPoint analysis;
};
struct ThermodynamicDataProvenance {
    std::string kind;
    std::optional<std::string> revision, upstream_sha256;
    double standard_pressure_Pa{standard_pressure};
};
// Identify only the pinned singleton by identity; copies and other inputs have
// no verified source metadata. Pressure describes the model's standard state.
ThermodynamicDataProvenance thermodynamic_data_provenance(const std::vector<Species>& data);
struct GridResult {
    std::string status;
    GridRequest request;
    ThermodynamicDataProvenance thermodynamic_data;
    std::vector<double> temperature_axis_K, x_axis;
    std::vector<GridPoint> points;
};
// Global validation errors throw; node failures are retained in points.
GridResult calculate_binary_grid(const GridRequest& request,
                                 const std::vector<Species>& data = nasa_species());
}
