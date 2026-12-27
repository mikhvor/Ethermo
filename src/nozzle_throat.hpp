#pragma once
#include "nozzle.hpp"
#include <array>
#include <cstddef>
#include <optional>
#include <stdexcept>
namespace ethermo {
// A failed pressure scan may be retried only when its missing low-pressure
// samples are accounted for by the lower temperature bound.
struct NozzleTemperatureLimit : std::runtime_error { using std::runtime_error::runtime_error; };
struct NozzleThroatTemperatureLimit final : NozzleTemperatureLimit {
    using NozzleTemperatureLimit::NozzleTemperatureLimit;
};
// A failed scan with no peak is distinct from multiple maxima or an internal gap.
struct NozzleThroatScanMiss : std::runtime_error { using std::runtime_error::runtime_error; };
struct ThroatSoundLimits {
    double lower_pressure_m_s{}, higher_pressure_m_s{};
};
// Finds and checks an observed local maximum; global uniqueness is not proven.
// The exit pressure in request is ignored. All pressures searched are below P0.
struct NozzleThroatResult {
    NozzleResult state;
    std::optional<double> sound_speed_m_s;
    std::array<double,2> search_pressure_bracket_Pa{};
    std::vector<std::string> warnings;
    std::optional<ThroatSoundLimits> sound_limits; // Only at a verified onset of condensation.
};
NozzleThroatResult solve_nozzle_throat(const NozzleRequest&,const std::vector<Species>&);
namespace detail {
// Probe at offsets from the log pressure of the local maximum. Both
// resolutions must agree with the central speed and the local flux peak.
double verify_throat_sound(const NozzleResult&,double basis_kg,double step,
                           const std::function<NozzleResult(double)>& probe);
}
// Opt-in strict scan: only this explicit exception may be skipped during the
// initial scan. Integrity, structural and unknown errors must propagate.
class ThroatRecoverableError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
enum class ThroatProbeStage { scan, refine, center, derivative };
enum class ThroatProbeStatus { started, ok, recoverable, fatal, cancelled, deadline };
struct ThroatProbe {
    double pressure_Pa{};
    ThroatProbeStage stage{};
    ThroatProbeStatus status{ThroatProbeStatus::started};
    // ASCII-safe bounded diagnostics; non-ASCII bytes are replaced with '?'.
    std::array<char, 256> error{};
    bool error_truncated{};
};
struct ThroatTrace {
    std::array<ThroatProbe, 64> probes{};
    std::array<LocalPSTrace, 64> local_ps{};
    std::size_t count{};
    std::size_t dropped{};
    bool interrupted{};
    CalculationCancelled::Reason interruption_reason{CalculationCancelled::Reason::cancelled};
    void reset() noexcept {
        for(auto& p:probes)p=ThroatProbe{};
        for(auto& p:local_ps)p=LocalPSTrace{};
        count=0;dropped=0;interrupted=false;
        interruption_reason=CalculationCancelled::Reason::cancelled;
    }
};
static_assert(sizeof(ThroatTrace) <= 192*1024, "Throat trace exceeds its per-point limit");
// Caller owns trace; it is reset at start and remains valid after exceptions.
// This evaluator is trusted to enforce the physical solver's own invariants.
NozzleThroatResult solve_nozzle_throat_strict(const NozzleRequest&,const std::function<NozzleResult(double)>&,ThroatTrace&,bool condensation=false);
// Test seam: the callback must execute the trusted nozzle solver; an arbitrary
// callback cannot establish equilibrium, KKT, EOS or physical phase stability.
NozzleThroatResult solve_nozzle_throat_with_evaluator(const NozzleRequest&,const std::function<NozzleResult(double)>&,bool condensation=false);
}
