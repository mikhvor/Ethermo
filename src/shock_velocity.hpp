#pragma once
#include "shock.hpp"
#include <optional>
namespace ethermo {
// All 33 sampled pressures had verified unbracketed energy endpoints.
// This does not establish what happens between samples.
class ShockAllSampledEnergyUnbracketed : public std::runtime_error {
public: using std::runtime_error::runtime_error;
};
// A complete scan had a contiguous, increasing set of successful probes,
// but no adjacent pair enclosed the requested velocity jump.
class ShockSampledVelocityUnbracketed : public std::runtime_error {
public: using std::runtime_error::runtime_error;
};
enum class ShockPressureStage { scan, endpoint, refinement };
enum class ShockPressureStatus { started, ok, unbracketed, fatal, cancelled, deadline, velocity_unbracketed, expansion };
struct ShockPressureProbe {
    double pressure_Pa{};
    ShockPressureStage stage{};
    ShockPressureStatus status{ShockPressureStatus::started};
    std::array<char,256> error{};
    bool error_truncated{};
};
struct ShockPressureTrace {
    std::array<ShockPressureProbe,163> probes{};
    std::size_t count{},dropped{},expansion_edges{};
    ShockPressureStatus status{ShockPressureStatus::started};
    std::array<char,256> error{};
    bool error_truncated{};
    bool interrupted{};
    CalculationCancelled::Reason interruption_reason{CalculationCancelled::Reason::cancelled};
    void reset() noexcept { for(auto& p:probes)p=ShockPressureProbe{};count=0;dropped=0;expansion_edges=0;status=ShockPressureStatus::started;error={};error_truncated=false;interrupted=false;interruption_reason=CalculationCancelled::Reason::cancelled; }
};
static_assert(sizeof(ShockPressureTrace)<=64*1024,"Shock pressure trace exceeds its per-search limit");
// Searches one supplied pressure interval. The parameter is the material
// velocity jump, not the shock-front speed and not verified ASTRA WS semantics.
struct ShockVelocityRequest {
    ShockRequest initial; // final_pressure_Pa is ignored
    double particle_velocity_jump_m_s{};
    double minimum_pressure_Pa{}, maximum_pressure_Pa{};
};
struct ShockVelocityResult {
    ShockResult state;
    double target_velocity_jump_m_s{}, velocity_residual_m_s{};
    std::array<double,2> requested_pressure_bracket_Pa{};
    std::array<double,2> final_pressure_bracket_Pa{};
    std::optional<std::array<double,2>> scanned_pressure_range_Pa{}; // auto grid endpoints; absent for manual search.
    unsigned iterations{};
    std::vector<std::string> warnings;
};
ShockVelocityResult solve_shock_velocity(const ShockVelocityRequest&,const std::vector<Species>&);
// Finds a sampled local pressure bracket within conservative gas bounds. The
// finite scan cannot establish global uniqueness or unsampled continuity.
ShockVelocityResult solve_shock_velocity_auto(const ShockRequest&,double particle_velocity_jump_m_s,
                                              const std::vector<Species>&);
// A caller-owned trace remains valid after failure or cancellation. Only
// validated energy misses and explicitly enabled expansions may be omitted at scan edges.
ShockVelocityResult solve_shock_velocity_auto_strict(const ShockRequest&,double,
                                              const std::vector<Species>&,ShockPressureTrace&);
#ifdef ETHERMO_SHOCK_VELOCITY_TESTING
namespace testing {
// Test-only hooks. Request mutation applies only to the actual test probe.
void set_shock_pressure_hook(std::function<void(ShockPressureStage,double)>);
void set_shock_pressure_request_hook(std::function<void(ShockPressureStage,ShockRequest&)>);
}
#endif
}
