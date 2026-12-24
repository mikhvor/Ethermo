#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace ethermo {
// A complete ASTRA.4/pc file carries its own ordered species directory.
// Keep the expected interval counts independent of the selected point data.
struct AstraBasIndex {
    std::map<std::string,std::size_t> intervals;
    std::size_t condensed_intervals(const std::string& name) const;
};
struct IndexedBasCatalog {
    AstraBasIndex index;
    std::vector<Species> species;
};
bool matches_astra_bas_index(std::string_view bytes);
// Check the fit separately from the directory's identity and temperature bounds.
bool matches_astra_bas_peroxide_fit(std::string_view bytes);
bool matches_astra_bas_nitrate_fits(std::string_view bytes);
// Only the checked upper fit of the requested Na(c) or K(c) may be extended in NoSol.
bool matches_astra_bas_nosol_fit(std::string_view bytes, std::string_view condensed_name);
// Identity-only lookup for DEL names outside the selected catalog.
// The returned rows have no thermodynamic intervals.
std::vector<Species> astra_bas_exclusion_identities(std::string_view bytes,
        const std::vector<ElementVector>& formulas);
IndexedBasCatalog decode_astra_bas_index(std::string_view bytes,
        const std::vector<ElementVector>& inventories, bool ionized, bool grouped,
        const std::vector<std::string>& omitted = {});
// Return the BAS atomic number, or zero for an unsupported element symbol.
unsigned astra_bas_atomic_number(std::string_view symbol);
// A mixture may contain either C/H/O or Li/Na/K/Mg/Ca/Cl, plus N and noble gases.
bool astra_bas_supports_inventory(const ElementVector& inventory);
// Maximum number of neutral gas interval rows in the supported binary catalog.
std::size_t astra_bas_neutral_row_limit() noexcept;
inline constexpr std::size_t astra_bas_carbon_intervals = 3;
std::size_t astra_bas_condensed_intervals(std::string_view canonical_name) noexcept;
std::size_t astra_bas_condensed_row_limit() noexcept;
// Recognize the original binary32 gaps without extending either polynomial.
bool astra_bas_rounding_gap(std::string_view canonical_name, double previous_max, double next_min) noexcept;
// Read the verified neutral gas records for the requested elements from the ASTRA.4/pc layout.
// Overlapping C2N and CH3O fits retain source order for first-covering-row selection.
std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory);
// A row must match at least one complete inventory. Elements from different
// compositions never create additional candidate compounds.
std::vector<Species> read_astra_bas_gas_mixtures(std::string_view bytes,
                                               const std::vector<ElementVector>& inventories);
// Include supported pure condensates. Equilibrium determines their amounts.
std::vector<Species> read_astra_bas_neutral_mixtures(std::string_view bytes,
                                                   const std::vector<ElementVector>& inventories);
// Group neutral intervals per species, including condensates, for a temperature search.
// Validate all source rows but keep only the first fit for C2N and CH3O.
std::vector<Species> read_astra_bas_grouped_neutral_mixtures(std::string_view bytes,
                                                           const std::vector<ElementVector>& inventories);
std::vector<std::string> astra_bas_neutral_names(const std::vector<ElementVector>& inventories);
// Ionized mixtures also include all compatible pure condensates.
// Keep the first fit per species in BAS order after verifying all source rows.
// The names describe the expected set, including the pinned NASA electron.
std::vector<Species> read_astra_bas_ionized_mixtures(std::string_view bytes,
                                                   const std::vector<ElementVector>& inventories);
std::vector<std::string> astra_bas_ionized_names(const std::vector<ElementVector>& inventories);
// For noble gases, group BAS intervals per species and add the pinned NASA electron.
std::vector<Species> read_astra_bas_ionized_noble_gases(std::string_view bytes, const ElementVector& inventory);
}
