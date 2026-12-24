#pragma once

#include "thermo.hpp"
#include <array>
#include <bitset>
#include <cstddef>
#include <string>
#include <vector>

namespace ethermo {

struct ShockTemperatureLimits {
    std::size_t max_catalog_species{4096};
    std::size_t max_species{512};
    std::size_t max_intervals_per_species{128};
    std::size_t max_segments{128};
    std::size_t max_references{262144};
    std::size_t max_estimated_bytes{8 * 1024 * 1024};
};

struct ShockTemperatureSpecies {
    std::string name;
    bool condensed{};
    int charge{};
    bool synthetic{}; // Explicitly retained but unavailable for NASA calculations.
    std::vector<std::array<double, 2>> intervals_K;
    std::bitset<element_count> elements{};
};

// Indices refer to ShockTemperaturePlan::species. Availability means only
// NASA interval coverage, not solver support, equilibrium, or completeness.
struct ShockTemperatureCoverage {
    std::vector<std::size_t> available;
    std::vector<std::size_t> unavailable;
};

struct ShockTemperatureSegment {
    double lower_K{}, upper_K{}; // Open boundaries.
    double first_interior_K{}, last_interior_K{};
    bool has_interior_point{};
    bool has_search_interval{}; // Two or more distinct binary64 points.
    // Empty when the open interval contains no representable binary64 point.
    ShockTemperatureCoverage coverage;
};

struct ShockTemperatureBoundary {
    double temperature_K{};
    ShockTemperatureCoverage coverage;
};

struct ShockTemperaturePlan {
    double minimum_K{}, maximum_K{};
    std::vector<ShockTemperatureSpecies> species;
    std::vector<ShockTemperatureSegment> segments;
    std::vector<ShockTemperatureBoundary> boundaries;
};

// NASA coverage only; does not execute a shock calculation or claim roots,
// stability, or chemical completeness. Includes compatible condensed phases
// even though a downstream gas-only solver may reject them. Synthetic records
// remain visible as unavailable. Exclusions are exact catalog names.
// Invalid input or structural limits throw and produce no partial plan;
// CalculationCancelled propagates. Memory accounting is an estimate, not a
// hard allocation bound. A null budget means no cooperative time limit.
ShockTemperaturePlan plan_shock_temperature_segments(
    const ElementVector& element_moles, bool ionized,
    const std::vector<std::string>& excluded_species,
    double minimum_K, double maximum_K, const std::vector<Species>& catalog,
    const ShockTemperatureLimits& limits = {},
    const CalculationBudget* budget = nullptr);

} // namespace ethermo
