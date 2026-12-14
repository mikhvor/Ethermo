#pragma once

#include <filesystem>
#include <vector>
#include "elements.hpp"

namespace ethermo {
struct DosJob;

std::filesystem::path local_astra_catalog_path();
// Empty for jobs outside the local ion catalog's scope.
std::vector<ElementVector> ionized_bas_inventories(const DosJob& job);
std::vector<ElementVector> inverse_bas_inventories(const DosJob& job);
std::vector<ElementVector> mx_bas_inventories(const DosJob& job);
// For automatic products only. The text supplement takes precedence over ASTRA.BAS beside the executable.
void apply_local_astra_catalog(DosJob& job, const std::filesystem::path& file);
}
