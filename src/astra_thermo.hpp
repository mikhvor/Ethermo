#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace ethermo {
inline constexpr std::size_t max_astra_thermo_records = 128;
// One species record per input row, in the original order.
enum class AstraRecordTerminator { endend, end };
std::vector<Species> parse_astra_thermo_records(const std::string& records,AstraRecordTerminator terminator=AstraRecordTerminator::endend);
void validate_astra_user_species(const std::vector<Species>& species);
void validate_astra_overlay(const std::vector<Species>& species);
void validate_astra_overlay_with_checkpoint(const std::vector<Species>& species,const std::function<void()>& checkpoint);
struct AstraSpeciesRows {
    std::vector<std::size_t> rows;
    std::optional<std::size_t> active_row;
    const Species* original{}; // Pinned NASA species for an Incomp replacement.
};
std::vector<AstraSpeciesRows> group_astra_records(const std::vector<Species>& records, bool overlay,
                                                  const std::function<void()>& checkpoint = {});
void locate_astra_intervals(const std::vector<Species>& records, double temperature_K,
                           std::vector<AstraSpeciesRows>& groups, const std::function<void()>& checkpoint);
void validate_astra_properties(const Species& row, double temperature_K);
std::vector<AstraSpeciesRows> select_astra_records(const std::vector<Species>& records,
        double temperature_K, bool overlay, const std::function<void()>& checkpoint = {});
// Resolves only an normalized ordered formula spelling with matching atoms.
const Species& resolve_astra_overlay_species(const Species& species);
const Species& resolve_astra_overlay_species_with_checkpoint(const Species& species,const std::function<void()>& checkpoint);
const Species* find_astra_overlay_species_with_checkpoint(const Species& species,const std::function<void()>& checkpoint);
}
