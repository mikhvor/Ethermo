#pragma once
#include "nozzle_throat.hpp"
namespace ethermo {
// Every failed low-pressure probe had entropy above the target at the
// lower temperature bound. No sampled pair bracketed the requested ratio.
struct NozzleAreaTemperatureLimit final : NozzleTemperatureLimit {
    using NozzleTemperatureLimit::NozzleTemperatureLimit;
};
struct NozzleAreaUnreachable final : std::runtime_error { using std::runtime_error::runtime_error; };
struct NozzleAreaGap {
    std::size_t target_index;
    bool temperature_limited;
    std::string cause;
    bool phase_limited{};
};
// A DOS list shares the throat and deadline. Only a missing pressure
// bracket or a verified temperature or phase limit is local to one target.
template<class Targets,class Calculate>
void solve_nozzle_targets(const Targets& targets,std::vector<NozzleAreaGap>* gaps,Calculate calculate) {
    if(gaps)gaps->clear();
    for(std::size_t i=0;i<targets.size();++i) {
        try {calculate(targets[i]);}
        catch(const NozzleAreaTemperatureLimit& error) {
            if(!gaps)throw;
            gaps->push_back({i,true,error.what()});
        } catch(const NozzleAreaUnreachable& error) {
            if(!gaps)throw;
            gaps->push_back({i,false,error.what()});
        } catch(const NozzlePhaseLimit& error) {
            if(!gaps)throw;
            gaps->push_back({i,false,error.what(),true});
        }
    }
}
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
struct FrozenSearch;
// The throat is recomputed for the request, never supplied by the caller.
// For a two-phase chamber, share the segmented P,S search and verify
// the selected paths before exposing any area results.
NozzleAreasResult solve_nozzle_areas(const NozzleRequest&, const std::vector<double>& area_ratios, const std::vector<Species>&,
                                      std::vector<NozzleAreaGap>* gaps=nullptr,FrozenSearch* condensed=nullptr);
// Test seam: evaluator must be the verified nozzle solver in production.
NozzleAreaResult solve_nozzle_area_with_evaluator(const NozzleRequest&, const NozzleThroatResult&, double area_ratio, const std::function<NozzleResult(double)>&);
}
