#pragma once
#include "empirical_mx.hpp"
namespace ethermo {
enum class EmpiricalMXInverseProperty { enthalpy, internal_energy, entropy };
enum class EmpiricalMXInverseProbeStatus { unstarted, started, ok, unavailable, fatal, cancelled, deadline };
struct EmpiricalMXInverseProbe {
    double temperature_K{};
    EmpiricalMXInverseProbeStatus status{EmpiricalMXInverseProbeStatus::unstarted};
    std::optional<double> residual;
    std::array<char,128> reason{};
    bool reason_truncated{};
};
struct EmpiricalMXInverseTrace {
    std::array<EmpiricalMXInverseProbe,9> probes{};
    EmpiricalMXInverseProbe refinement{};
    unsigned refinement_count{};
    std::array<double,2> requested_temperature_K{}, searched_temperature_K{};
};
struct EmpiricalMXInverseRequest {
    EmpiricalMXRequest base;
    EmpiricalMXInverseProperty property{};
    double target{}, minimum_K{}, maximum_K{};
    const CalculationBudget* budget{};
    EmpiricalMXInverseTrace* trace{}; // optional caller-owned bounded sink
};
struct EmpiricalMXInverseResult {
    EmpiricalMXResult state;
    EmpiricalMXInverseProperty property{};
    double target{}, residual{}, scale{};
    std::array<double,2> requested_temperature_K{}, searched_temperature_K{}, final_bracket_K{};
    std::array<EmpiricalMXInverseProbe,9> probes{};
    unsigned iterations{};
    std::vector<std::string> warnings;
};
// Diagnostic inverse of the empirical Na/K model; the result is always local
// and partial. Results between samples, outside 1100–1300 K, stability and
// thermodynamic consistency are not established.
EmpiricalMXInverseResult solve_empirical_mx_inverse(const EmpiricalMXInverseRequest&,const std::vector<Species>&);
}
