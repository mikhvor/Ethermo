#pragma once

#include "thermo.hpp"
#include <array>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace ethermo {
// This model evolves an arbitrary conditional coordinate, not physical time.
struct RelaxSpecies { std::string name; double amount_mol{}; double mobility{}; };
struct RelaxRequest {
    double temperature_K{}, pressure_Pa{}, target_tau{};
    unsigned points{};
    double rtol{1e-6};
    std::vector<RelaxSpecies> species;
};
struct RelaxPoint {
    unsigned index{};
    double tau{};
    bool reached{};
    double G_J{};
    std::vector<double> amounts;
    std::array<double, 4> element_residuals_mol{};
};
struct RelaxDiagnostics {
    unsigned accepted_steps{}, rejected_steps{};
    std::optional<std::string> reason;
    std::optional<double> linear_residual;
};
struct RelaxResult {
    bool complete{};
    double tau{}, target_tau{}, temperature_K{}, pressure_Pa{}, G_J{};
    std::vector<RelaxSpecies> species;
    std::array<double, 4> element_residuals_mol{};
    RelaxDiagnostics diagnostics;
    std::vector<RelaxPoint> trajectory;
    std::vector<std::string> warnings;
};
// Production permits only the explicitly identified neutral species of the pinned NASA table.
// Invalid global inputs throw. Numerical limitations return incomplete with a reason.
RelaxResult conditional_relaxation(const RelaxRequest& request);

// Internal testing seams; synthetic species must explicitly be marked neutral.
#ifdef ETHERMO_RELAXATION_TESTING
namespace relaxation_test {
struct SyntheticSpecies { Species species; bool neutral{}; };
struct Options {
    unsigned max_attempts{100000};
    std::function<void(const RelaxPoint&)> accepted_observer;
    // Return true to force a recoverable stage rejection, never a successful calculation.
    std::function<bool()> reject_stage;
};
struct Derivative {
    std::vector<double> values;
    std::vector<unsigned> independent_rows;
    double linear_residual{};
    double rcond{};
};
RelaxResult run(const RelaxRequest&, const std::vector<SyntheticSpecies>&, const Options& = {});
Derivative derivative(const RelaxRequest&, const std::vector<SyntheticSpecies>&);
}
#endif // ETHERMO_RELAXATION_TESTING
} // namespace ethermo
