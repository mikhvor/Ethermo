#pragma once

#include "thermo.hpp"

namespace ethermo::detail {

// Inputs already checked for compatibility and evaluated at the requested T.
// A missing result leaves the gas-phase solver in charge of the calculation.
struct PhaseCandidates {
    const std::vector<const Species*>& species;
    const std::vector<double>& g_rt;
};
// Candidate for a gas in equilibrium with saturated condensates. The caller
// verifies the complete equilibrium system on the original inventory.
struct SaturationCandidate {
    std::vector<double> potentials;
    double log_gas_moles{},charge_potential{};
    std::vector<std::pair<std::size_t,double>> solids;
    unsigned iterations{};
};
enum class SeedMode { standard, projected, complete_basis };
std::optional<SaturationCandidate> condensed_gas_seed(const Request&,const std::vector<int>& active,
                                                    PhaseCandidates gases,PhaseCandidates solids,
                                                    unsigned max_iterations,SeedMode mode=SeedMode::standard);

// Rank the solids for a saturation trial using a linear Gibbs minimum.
// The full equilibrium calculation must still certify the vapor and solids.
std::vector<std::size_t> saturation_order(const Request&,const std::vector<int>& coupled,
                                          PhaseCandidates gases,PhaseCandidates solids,
                                          unsigned& iterations,unsigned limit);

std::optional<Result> try_condensed_tp(const Request&,const std::vector<int>& active,
                                       PhaseCandidates gases,PhaseCandidates solids,
                                       unsigned max_iterations);

// Used by inverse solvers to reject nonunique distributions of pure phases.
bool independent_condensates(const std::vector<const Species*>& phases,const ElementVector& inventory);

} // namespace ethermo::detail
