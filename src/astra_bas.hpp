#pragma once
#include "thermo.hpp"
#include <string_view>
#include <vector>

namespace ethermo {
// Read the verified neutral gas records for the requested elements from the ASTRA.4/pc layout.
std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory);
}
