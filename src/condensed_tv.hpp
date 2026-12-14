#pragma once
#include "condensed_tp.hpp"

namespace ethermo::detail {
// Candidate for a gas in equilibrium with saturated condensates. The caller
// verifies the complete equilibrium system on the original inventory.
struct BinarySaturation {
    std::vector<double> potentials;
    double log_gas_moles{},charge_potential{};
    std::vector<std::pair<std::size_t,double>> solids;
    unsigned iterations{};
};
std::optional<BinarySaturation> binary_saturation(const Request&,const std::vector<int>& active,
                                                 PhaseCandidates gases,PhaseCandidates solids,
                                                 unsigned limit);
} // namespace ethermo::detail
