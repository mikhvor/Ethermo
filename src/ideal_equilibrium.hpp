#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <string>
#include <vector>
namespace ethermo {
struct MXActiveSetStall : std::runtime_error { using std::runtime_error::runtime_error; };
// An inactive phase is too close to saturation to certify its stability.
struct MXPhaseIndeterminate : std::runtime_error {
    MXPhaseIndeterminate():std::runtime_error("phase stability indeterminate") {}
};
// Each condensed group is an ideal solution; a one-species group is a pure phase.
// Groups and gas may not repeat any species identity. No ions, FIX or volume input.
struct IdealTPRequest {
    double temperature_K{}, pressure_Pa{};
    ElementVector element_moles{};
    std::vector<std::string> gas_species;
    std::vector<std::vector<std::string>> condensed_groups;
    const CalculationBudget* budget{};
};
struct IdealTPResult {
    Result result;
    // Parallel to result.amounts: 0 = gas, i+1 = condensed_groups[i].
    std::vector<std::size_t> phase_indices;
};
IdealTPResult solve_ideal_tp(const IdealTPRequest&, const std::vector<Species>&);
namespace detail {
// Given a verified pure-phase result, check the two consecutive condensed
// components at offset and offset+1 as a single absent ideal solution.
bool stable_without_binary(const Result&,std::size_t offset,const std::vector<Species>&,
                           const CalculationBudget* budget);
}
}
