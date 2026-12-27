#pragma once

#include <filesystem>
#include <string>
#include <vector>
#include "elements.hpp"

namespace ethermo {
struct DosJob;

std::filesystem::path local_astra_catalog_path();
// Empty for jobs outside the local ion catalog's scope.
std::vector<ElementVector> ionized_bas_inventories(const DosJob& job);
std::vector<ElementVector> inverse_bas_inventories(const DosJob& job);
std::vector<ElementVector> mx_bas_inventories(const DosJob& job);
bool nosol_alkali_feed(const ElementVector& feed);
std::vector<ElementVector> nosol_bas_inventories(const DosJob& job);
std::vector<ElementVector> shock_bas_inventories(const DosJob& job);
std::vector<ElementVector> incomp_bas_inventories(const DosJob& job);
// Automatic products and explicit Incomp END jobs. An installed supplement
// takes precedence for compositions matching at least one of its rows.
void apply_local_astra_catalog(DosJob& job, const std::filesystem::path& file);
// Shared command-line and GUI selection, including explicit product lists.
void prepare_dos_products(DosJob& job, const std::vector<std::string>& requested);
}
