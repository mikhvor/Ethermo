#pragma once
#include "segment_search.hpp"
#include "ps.hpp"
#include "vs.hpp"
#include <optional>
#include <string>
#include <vector>

namespace ethermo {
// Limits apply across the whole request. Memory is an estimate of retained
// output, not a hard heap cap; callers requiring a hard cap need isolation.
struct SegmentExecutionLimits {
    SegmentPlannerLimits planner{};
    std::size_t max_probes{4096};
    std::size_t max_results{256};
    std::size_t max_estimated_output_bytes{8*1024*1024};
    unsigned max_iterations_per_bracket{200};
};
enum class SegmentAttemptStatus { unverified, root, failed };
inline constexpr char segment_search_finished[] = "Other possible roots and physical completeness remain unverified";
inline constexpr char segment_not_examined[] = "Not examined; see execution stop reason";
struct SegmentAttempt {
    SegmentAttemptStatus status{SegmentAttemptStatus::unverified};
    std::string reason{segment_not_examined};
    std::optional<HPResult> hp;
    std::optional<UVResult> uv;
    std::optional<PSResult> ps;
    std::optional<VSResult> vs;
    bool decreasing_entropy{};
    std::optional<InverseEndpointValues> unmatched_endpoints;
};
struct SegmentBoundaryAttempt {
    SegmentAttemptStatus status{SegmentAttemptStatus::unverified};
    std::string reason{segment_not_examined};
    std::optional<Result> state;
    double residual_J{}, energy_scale_J{};
    double entropy_residual_J_per_K{}, entropy_scale_J_per_K{};
    // A verified direct state can miss the inverse target. Retain only
    // its scalar property for diagnostics, never the state as a solution.
    std::optional<double> unmatched_property_SI;
};
struct SegmentPointExecution { std::vector<SegmentAttempt> segments; std::vector<SegmentBoundaryAttempt> boundaries; };
struct SegmentExecution {
    SegmentPlan plan;
    std::vector<SegmentPointExecution> points;
    std::size_t probes{};
    std::size_t roots{};
    bool unverified{true};
    std::string stop_reason;
};
// Builds the plan itself from the same immutable data used by the solvers.
// This controlled C++ API takes no external evaluator. A budget is cooperative;
// it cannot stop a blocking callback or provide a hard worker memory/time cap.
// Exact boundary probes report local matches only; completeness remains unverified.
SegmentExecution execute_segment_search(const std::vector<SegmentPointInput>& points,
                                        double minimum_K,double maximum_K,
                                        const std::vector<Species>& catalog,
                                        const SegmentExecutionLimits& limits={},
                                        const CalculationBudget* budget=nullptr);
}
