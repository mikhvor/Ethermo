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

// Starting point for an ideal binary solution. Phase amounts use the
// inventory scale of the Newton system. Gas is phase zero and each solid
// component maps to its consecutive one-based group in the original problem.
struct ProjectedSolutionSeed {
    std::vector<double> potentials,phase_amounts;
    std::vector<std::size_t> active;
    unsigned iterations{};
};
std::optional<ProjectedSolutionSeed> projected_solution_seed(
    const Request&,const std::vector<int>& active_elements,std::size_t coupled_count,
    PhaseCandidates gases,PhaseCandidates solids,const std::vector<std::size_t>& groups,double scale);

// Rank the solids for a saturation trial using a linear Gibbs minimum.
// The full equilibrium calculation must still certify the vapor and solids.
std::vector<std::size_t> saturation_order(const Request&,const std::vector<int>& coupled,
                                          PhaseCandidates gases,PhaseCandidates solids,
                                          unsigned& iterations,unsigned limit);

std::optional<Result> try_condensed_tp(const Request&,const std::vector<int>& active,
                                       PhaseCandidates gases,PhaseCandidates solids,
                                       unsigned max_iterations);

// Full column rank of the neutral species' stoichiometries on the
// elements present. The caller checks which phases may participate.
bool independent_neutral_species(const std::vector<const Species*>&,const ElementVector& inventory);

// Used by inverse solvers to reject nonunique distributions of pure phases.
bool independent_condensates(const std::vector<const Species*>& phases,const ElementVector& inventory);

} // namespace ethermo::detail
