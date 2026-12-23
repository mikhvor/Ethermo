#pragma once
#include "nozzle_throat.hpp"
namespace ethermo {
// Every failed low-pressure probe had entropy above the target at the
// lower temperature bound. No sampled pair bracketed the requested ratio.
struct NozzleAreaTemperatureLimit final : NozzleTemperatureLimit {
    using NozzleTemperatureLimit::NozzleTemperatureLimit;
};
// Searches the lower-pressure branch of the observed local throat. A finite
// scan cannot prove continuity, supersonic flow or global uniqueness.
struct NozzleAreaResult {
    NozzleResult state;
    double requested_area_ratio{}, actual_area_ratio{}, relative_residual{};
    std::array<double,2> pressure_bracket_Pa{}, successful_scan_range_Pa{};
    unsigned iterations{};
    std::vector<std::string> warnings;
};
struct NozzleAreasResult {
    NozzleThroatResult throat;
    std::vector<NozzleAreaResult> sections;
};
// The throat is recomputed for the request, never supplied by the caller.
NozzleAreasResult solve_nozzle_areas(const NozzleRequest&, const std::vector<double>& area_ratios, const std::vector<Species>&);
// Test seam: evaluator must be the verified nozzle solver in production.
NozzleAreaResult solve_nozzle_area_with_evaluator(const NozzleRequest&, const NozzleThroatResult&, double area_ratio, const std::function<NozzleResult(double)>&);
}
