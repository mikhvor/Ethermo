#pragma once
#include "ps.hpp"
namespace ethermo {
enum class LocalProbeStatus : unsigned char { unstarted, started, ok, error, cancelled };
enum class LocalProbeSolver : unsigned char { unknown, ideal, ordinary };
struct LocalTraceProbe {
    double temperature_K{}, entropy_residual_J_per_K{};
    bool has_residual{};
    LocalProbeStatus status{LocalProbeStatus::unstarted};
    LocalProbeSolver solver{LocalProbeSolver::unknown};
    std::array<char,48> primary_error{}, error{};
};
struct LocalPSTrace {
    std::array<LocalTraceProbe,17> probes{};
    std::array<double,2> requested_temperature_K{}, bracket_K{};
    bool bracket_found{}, entered{}, inverse_started{}, inverse_completed{};
    std::array<char,48> full_error{};
    std::array<std::array<std::array<char,24>,4>,2> bracket_phases{};
    std::array<unsigned,2> phase_count{}, phases_dropped{};
    unsigned truncated_strings{};
};
// Validate coverage and phase structure on the complete requested interval.
// This does not evaluate equilibrium or prove phase stability.
void preflight_pure_ps(const PSRequest&, const std::vector<Species>&);
// Check the selected path and return joins for separate evaluation.
// For the original NASA C(gr) and (when enabled) Na2 and K2 fits the caller
// must also bound the change of H and S in the equilibrated mixture.
std::vector<double> preflight_pa_path(const PSRequest&,const std::vector<Species>&,bool check_alkali_dimers=false);
struct PurePSLocalProbe {
    double temperature_K{};
    bool successful{};
    std::string error;
    std::string solver;
    std::string primary_error;
    std::optional<double> entropy_residual_J_per_K;
    std::vector<std::string> active_condensed_phases;
};
// Non-cancellation failure of the alternate TP during the final inverse.
// Its nested exception preserves the actual alternate error type.
struct PurePSAlternateFailure : std::runtime_error {
    std::string primary_error, alternate_error;
    PurePSAlternateFailure(std::string first, std::string second)
        : std::runtime_error("Both P,S TP solvers failed: "+first+"; "+second),
          primary_error(std::move(first)), alternate_error(std::move(second)) {}
};
struct PurePSLocalFailure : std::runtime_error {
    std::array<double,2> requested_temperature_K{};
    std::vector<PurePSLocalProbe> probes;
    PurePSLocalFailure(const std::string& reason, std::array<double,2> requested,
                       std::vector<PurePSLocalProbe> values)
        : std::runtime_error(reason), requested_temperature_K(requested), probes(std::move(values)) {}
};
struct PurePSLocalAmbiguity : PurePSLocalFailure { using PurePSLocalFailure::PurePSLocalFailure; };
// Every numeric PA probe succeeded and exceeded the requested entropy.
struct PurePSLocalBelowRange : PurePSLocalFailure { using PurePSLocalFailure::PurePSLocalFailure; };
struct PurePSLocalResult {
    PSResult result;
    std::array<double,2> requested_temperature_K{};
    std::array<double,2> local_temperature_K{};
    std::vector<PurePSLocalProbe> probes;
};
// Diagnostic local search. Probe values only suggest a bracket; the ordinary
// inverse solver rechecks its endpoints and result. Global completeness and
// phase stability between samples are not established. Cancellation propagates
// unchanged; if a caller-owned sink is supplied it retains started probes.
PurePSLocalResult solve_pure_ps_local(const PSRequest&, const std::vector<Species>&, LocalPSTrace* trace = nullptr);
// Numeric PA may retry a singular ideal TP on exactly the same candidates
// in Noion as well as Ion. The caller reports any such retry to the user.
PurePSLocalResult solve_pa_local(const PSRequest&,const std::vector<Species>&,LocalPSTrace*,bool& alternate);
PSResult solve_pa_segment(const PSRequest&,const std::vector<Species>&,InverseDomain,bool& alternate);
// For no FIX and no solution phases: each condensed candidate is pure.
// A caller must use an appropriate bounded CalculationBudget if desired.
// Temperature coverage, selected phases and element/charge balances are
// validated, but uniqueness and behavior between probes are not proven.
PSResult solve_pure_ps(const PSRequest&, const std::vector<Species>&);
PSResult solve_pure_ps_segment(const PSRequest&,const std::vector<Species>&,InverseDomain);
}
