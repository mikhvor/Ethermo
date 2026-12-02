#pragma once
#include "command.hpp"
#include <array>
#include <string>
#include <vector>

namespace ethermo {
struct DosComponent { std::string formula; double original_percent{}, normalized_percent{}; };
struct DosJob {
    std::string source;
    std::array<double, 4> elements{};
    bool hp{};
    double pressure_MPa{}, temperature_K{}, enthalpy_kJ_kg{};
    std::string axis;
    std::vector<double> values;
    std::vector<std::string> warnings;
    std::vector<DosComponent> components;
    double percentage_sum{};
};
std::vector<std::string> dos_default_candidates();
struct DosOptions {
    std::vector<std::string> candidates{dos_default_candidates()};
    double t_min{1000}, t_max{4000};
};
std::array<double,4> formula_atoms(const std::string& formula);
DosJob parse_dos(const std::string& text);
ParsedCommand fuel_request(const std::string& fuel, double fuel_kg, double fuel_h_kJ_kg,
                           const std::string& oxidizer, double oxidizer_kg, double oxidizer_h_kJ_kg,
                           double pressure_MPa, double t_min, double t_max,
                           const std::vector<std::string>& candidates);
}
