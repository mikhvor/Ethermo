#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <string>
#include <vector>
namespace ethermo {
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
}
