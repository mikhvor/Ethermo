#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace ethermo {
// Return the BAS atomic number, or zero for an unsupported element symbol.
unsigned astra_bas_atomic_number(std::string_view symbol);
// Maximum number of neutral gas interval rows in the supported binary catalog.
std::size_t astra_bas_neutral_row_limit() noexcept;
inline constexpr std::size_t astra_bas_carbon_intervals = 3;
// Read the verified neutral gas records for the requested elements from the ASTRA.4/pc layout.
// Overlapping C2N and CH3O fits retain source order for first-covering-row selection.
std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory);
// A row must match at least one complete inventory. Elements from different
// compositions never create additional candidate compounds.
std::vector<Species> read_astra_bas_gas_mixtures(std::string_view bytes,
                                               const std::vector<ElementVector>& inventories);
// Include C(c) for every carbon-bearing inventory. Equilibrium determines its amount.
std::vector<Species> read_astra_bas_neutral_mixtures(std::string_view bytes,
                                                   const std::vector<ElementVector>& inventories);
// Group neutral intervals per species, including C(c), for a temperature search.
// Validate all source rows but keep only the first fit for C2N and CH3O.
std::vector<Species> read_astra_bas_grouped_neutral_mixtures(std::string_view bytes,
                                                           const std::vector<ElementVector>& inventories);
std::vector<std::string> astra_bas_neutral_names(const std::vector<ElementVector>& inventories);
// Ionized C/H/N/O and noble gas mixtures include C(c) when carbon is present.
// Keep the first fit per species in BAS order after verifying all source rows.
// The names describe the expected set, including the pinned NASA electron.
std::vector<Species> read_astra_bas_ionized_mixtures(std::string_view bytes,
                                                   const std::vector<ElementVector>& inventories);
std::vector<std::string> astra_bas_ionized_names(const std::vector<ElementVector>& inventories);
// For noble gases, group BAS intervals per species and add the pinned NASA electron.
std::vector<Species> read_astra_bas_ionized_noble_gases(std::string_view bytes, const ElementVector& inventory);
}
