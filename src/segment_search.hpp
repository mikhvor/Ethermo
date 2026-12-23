#pragma once

#include "thermo.hpp"
#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace ethermo {
class CalculationBudget;

// Every point must already have been normalized and resolved by the DOS
// input layer. FIX/DEL contain exact catalog IDs, never unparsed formulas.
enum class SegmentMode { hp, uv, ps, vs };
struct SegmentPointInput {
    std::size_t index{};
    std::vector<std::pair<std::string,double>> coordinates;
    SegmentMode mode{SegmentMode::hp};
    double pressure_Pa{}, volume_m3{}, target_energy_J{};
    double target_entropy_J_per_K{};
    ElementVector element_moles{};
    bool ionized{};
    std::vector<std::pair<std::string,double>> fixed_species;
    std::vector<std::string> excluded_species;
    std::string input_error; // Preserve a previously rejected series point.
    // Domain boundaries of mandatory table records outside a manual product list.
    std::vector<double> additional_boundaries_K;
    // Ordinary DOS P,S and V,S may sample gas in equilibrium with pure phases.
    bool allow_condensed_entropy{};
    // A manually restricted product set need not include all atomic ions.
    bool manual_candidates{};
    // User-supplied gas fits can push a background ion below the numeric
    // range at the cold endpoint of an otherwise usable Incomp interval.
    bool ionized_overlay{};
    // A catalog search can use a narrower temperature range per mixture.
    // Both endpoints must lie in the range of the enclosing search.
    std::optional<std::array<double,2>> temperature_range_K;
    // One FIX amount per phase family. Its ID is the first of the alternatives.
    std::map<std::string,std::vector<std::string>> fixed_condensates;
    bool allow_negligible_traces{};
    bool allow_fixed_condensate_volume{};
    bool allow_forced_zeros{};
};
struct SegmentPlannerLimits {
    std::size_t max_points{256};
    std::size_t max_species_per_point{512};
    std::size_t max_segments_per_point{128};
    std::size_t max_total_references{262144};
    std::size_t max_estimated_bytes{8*1024*1024};
    std::size_t max_catalog_species{4096};
    std::size_t max_intervals_per_species{128};
};
struct SegmentSpeciesInfo {
    std::string name;
    bool condensed{};
    int charge{};
    bool fixed{};
    double fixed_moles{};
    std::vector<std::array<double,2>> intervals_K;
    std::size_t fixed_index{}; // Position in input.fixed_species when fixed.
};
// Indices refer to SegmentPointPlan::species. A fixed species is never a free
// candidate. All records remain explicitly unverified, even when data cover it.
struct SegmentCoverage {
    std::vector<std::size_t> free_available;
    std::vector<std::size_t> free_unavailable;
    // A phase family contributes one selected ID or its first ID as unavailable.
    std::vector<std::size_t> fixed_available;
    std::vector<std::size_t> fixed_unavailable;
    bool unverified{true};
    std::string reason;
    bool missing_ion_coverage{};
    bool fully_fixed{}; // All atoms are bound. A free gas candidate is optional.
};
struct TemperatureSegment {
    double lower_K{}, upper_K{}; // Both endpoints are open.
    double first_interior_K{}, last_interior_K{};
    bool has_search_interval{}; // Requires two distinct binary64 points.
    SegmentCoverage coverage;
};
struct TemperatureBoundary {
    double temperature_K{};
    SegmentCoverage coverage;
};
struct SegmentPointPlan {
    SegmentPointInput input;
    ElementVector remaining_moles{};
    std::vector<SegmentSpeciesInfo> species;
    std::vector<TemperatureSegment> segments;
    std::vector<TemperatureBoundary> boundaries;
    std::string error; // Point cannot be planned; other series points remain.
};
struct SegmentPlan {
    double minimum_K{}, maximum_K{};
    std::vector<SegmentPointPlan> points;
    bool unverified{true};
};

// Pure planning only: no TP/TV calls, roots, completeness or physical claims.
// Invalid global input or a reached structural limit throws std::runtime_error
// and returns no partial plan. A bad individual point is retained with error.
// CalculationCancelled propagates unchanged. A null budget is only for
// controlled callers; callers needing a hard resource cap must use isolation.
SegmentPlan plan_temperature_segments(const std::vector<SegmentPointInput>& points,
                                      double minimum_K,double maximum_K,
                                      const std::vector<Species>& data,
                                      const SegmentPlannerLimits& limits={},
                                      const CalculationBudget* budget=nullptr);
}
