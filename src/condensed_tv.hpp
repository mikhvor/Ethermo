#pragma once
#include "condensed_tp.hpp"

namespace ethermo::detail {
// Candidate for a gas in equilibrium with saturated condensates. The caller
// verifies the complete equilibrium system on the original inventory.
struct SaturationCandidate {
    std::vector<double> potentials;
    double log_gas_moles{},charge_potential{};
    std::vector<std::pair<std::size_t,double>> solids;
    unsigned iterations{};
};
// The request contains the remaining inventory. The original totals let
// the saturated phase balance cancel a fixed ion before rounding.
struct FixedVapor {
    const ElementVector& original;
    const std::vector<std::pair<const Species*,double>>& species;
    double moles,net_charge;
};
std::optional<SaturationCandidate> binary_saturation(const Request&,const std::vector<int>& active,
                                                 PhaseCandidates gases,PhaseCandidates solids,
                                                 unsigned limit,const FixedVapor* fixed=nullptr);
std::optional<SaturationCandidate> ternary_saturation(const Request&,const std::vector<int>& active,
                                                     PhaseCandidates gases,PhaseCandidates solids,
                                                     unsigned limit);
} // namespace ethermo::detail
