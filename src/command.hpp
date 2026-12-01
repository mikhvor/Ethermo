#pragma once
#include "thermo.hpp"
#include <string>
#include <vector>

namespace ethermo {
struct ParsedCommand { bool hp{}; Request tp; HPRequest hp_request; };
ParsedCommand parse_command(const std::vector<std::string>& args, const std::vector<Species>& data);
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string usage();
}
