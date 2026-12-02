#pragma once
#include "thermo.hpp"
#include "phase_grid.hpp"
#include "transport.hpp"
#include <optional>
#include <string>
#include <vector>

namespace ethermo {
struct ParsedCommand { bool hp{}; Request tp; HPRequest hp_request; bool has_mass{}; MassResult mass; std::optional<TransportPairPolicy> transport; };
ParsedCommand parse_command(const std::vector<std::string>& args, const std::vector<Species>& data);
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string command_result(const ParsedCommand& request, const std::vector<Species>& data);
struct CommandOutput { std::string text; int exit_code; std::optional<GridResult> grid; };
CommandOutput execute_command(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string usage();
}
