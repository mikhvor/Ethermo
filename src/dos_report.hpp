#pragma once
#include "dos_parser.hpp"
#include "phase_grid.hpp"
#include <optional>
namespace ethermo {
struct DosPoint {
    std::size_t index{};
    std::optional<double> value;
    std::optional<CommandOutput> output;
    std::string error;
};
struct DosResult {
    DosJob job;
    DosOptions options;
    std::string encoding{"utf8"};
    std::string status;
    ThermodynamicDataProvenance thermodynamic_data;
    std::vector<std::string> warnings;
    std::vector<DosPoint> points;
};
DosResult execute_dos(const DosJob&, const DosOptions&, const std::vector<Species>&,
                      const CommandSolvers& = {solve, solve_hp});
std::string dos_json(const DosResult&);
std::string dos_report(const DosResult&);
std::string command_report(const CommandOutput&);
std::string decode_dos(const std::string& bytes, const std::string& encoding);
}
