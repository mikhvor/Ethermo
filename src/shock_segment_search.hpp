#pragma once
#include "shock_temperature_segments.hpp"
#include "shock_velocity.hpp"
#include <memory>

namespace ethermo {

// PS has a prescribed downstream pressure. There is no velocity scan.
struct ShockPSSearch {
    std::vector<ShockResult> roots;
    std::vector<std::string> warnings;
    bool segmented{};
    bool extended{};
};
ShockPSSearch search_shock_ps(const ShockRequest& request, bool extend_if_missing,
    const std::vector<std::string>& exclusions, const std::vector<Species>& catalog,
    const CalculationBudget& budget, std::optional<std::array<double,2>> extension_bounds={});

enum class ShockSegmentStatus { unsearched, found, sampled_unbracketed, failed, velocity_unbracketed };
struct ShockSegmentAttempt {
    ShockSegmentStatus status{ShockSegmentStatus::unsearched};
    std::vector<std::string> candidates;
    std::vector<std::string> unavailable;
    std::vector<std::string> omitted_condensed;
    std::optional<ShockVelocityResult> result;
    std::shared_ptr<ShockPressureTrace> pressure_trace;
    bool pressure_trace_omitted{};
    std::size_t expansion_edges{};
    std::string error;
};
struct ShockSegmentSearch {
    // Absent if planning was interrupted; the requested region is unsearched.
    std::optional<ShockTemperaturePlan> plan;
    // At most eight pressure traces are retained per search; later attempts
    // set pressure_trace_omitted and still execute using bounded scratch space.
    // Indexed like plan->segments, although search order is descending.
    std::vector<ShockSegmentAttempt> attempts;
    std::vector<std::size_t> attempted_order;
    // Every exact boundary remains unsearched, irrespective of segment results.
    bool interrupted{};
    std::string stop_reason;
    bool skipped_missing_elements{};
    std::string initial_error; // Why the full-range solve required local searches.
};

// Diagnostic only. Never certifies a complete solution or stable phases.
// Exact boundaries, other pressure branches and the area outside [minimum_K,
// maximum_K] are not searched. Automatic selection only: request.candidates
// must be empty. request.budget must be null or refer to the supplied budget;
// all attempts share that budget, without extending its deadline.
ShockSegmentSearch search_shock_segments(const ShockRequest& request, double jump,
    const std::vector<std::string>& exclusions, const std::vector<Species>& catalog,
    const CalculationBudget& budget);
}
