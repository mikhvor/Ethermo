#pragma once

#include <filesystem>

namespace ethermo {
struct DosJob;

std::filesystem::path local_astra_catalog_path();
// Call only when the user requests automatic products with the bundled base catalog.
void apply_local_astra_catalog(DosJob& job, const std::filesystem::path& file);
}
