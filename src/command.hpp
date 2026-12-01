#pragma once
#include "thermo.hpp"
#include <string>
#include <vector>

namespace ethermo {
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string usage();
}
