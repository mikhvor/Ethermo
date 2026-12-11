#pragma once
#include "thermo.hpp"
#include <string_view>
#include <vector>

namespace ethermo {
// Read the verified neutral gas records for the requested elements from the ASTRA.4/pc layout.
std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory);
// For noble gases, group BAS intervals per species and add the pinned NASA electron.
std::vector<Species> read_astra_bas_ionized_noble_gases(std::string_view bytes, const ElementVector& inventory);
}
