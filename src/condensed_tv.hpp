#pragma once
#include "condensed_tp.hpp"

namespace ethermo::detail {

// Check the returned gas and condensed amounts on the three coupled
// elements, excluding the independent monatomic carrier gases.
void verify_solution_traces(const Request&,const std::vector<int>& coupled,
                            const std::vector<const Species*>& ordered,const Result&);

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
// Excludes only elements represented exclusively by monatomic gases.
std::vector<int> coupled_phase_elements(const Request&,const std::vector<int>& active,
                                        PhaseCandidates gases,PhaseCandidates solids);
std::optional<SaturationCandidate> ternary_saturation(const Request&,const std::vector<int>& active,
                                                     PhaseCandidates gases,PhaseCandidates solids,
                                                     unsigned limit,bool project_solid=false,
                                                     std::optional<std::size_t> binary_first=std::nullopt);
} // namespace ethermo::detail
