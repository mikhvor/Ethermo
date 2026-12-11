#pragma once

#include <filesystem>
#include "elements.hpp"

namespace ethermo {
struct DosJob;

std::filesystem::path local_astra_catalog_path();
bool ionized_noble_bas_inventory(const DosJob& job, ElementVector& inventory);
// For automatic products only. The text supplement takes precedence over ASTRA.BAS beside the executable.
void apply_local_astra_catalog(DosJob& job, const std::filesystem::path& file);
}
