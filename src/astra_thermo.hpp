#pragma once
#include "thermo.hpp"
#include <string>
#include <vector>

namespace ethermo {
// Parses only one neutral gas interval per formula; no built-in records.
enum class AstraRecordTerminator { endend, end };
std::vector<Species> parse_astra_thermo_records(const std::string& records,AstraRecordTerminator terminator=AstraRecordTerminator::endend);
void validate_astra_user_species(const std::vector<Species>& species);
void validate_astra_overlay(const std::vector<Species>& species);
// Resolves only an exact ASCII case-insensitive identifier with matching atoms.
const Species& resolve_astra_overlay_species(const Species& species);
}
