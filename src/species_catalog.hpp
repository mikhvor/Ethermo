#pragma once
#include "thermo.hpp"
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace ethermo {
struct CatalogError : std::runtime_error {
    std::optional<std::size_t> line;
    std::string id;
    CatalogError(std::string message, std::optional<std::size_t> line_number = {}, std::string species_id = {});
};
struct ImportedProvenance {
    std::string id, source, license, reference_state;
    ElementVector atoms{};
    std::vector<std::array<double, 2>> intervals_K;
};
class CatalogSnapshot {
public:
    const std::vector<Species>& species() const { return species_; }
    const std::vector<ImportedProvenance>& imports() const { return imports_; }
    const std::string& sha256() const { return sha256_; }
private:
    std::vector<Species> species_;
    std::vector<ImportedProvenance> imports_;
    std::string sha256_;
    friend CatalogSnapshot import_catalog(const std::filesystem::path&);
    friend CatalogSnapshot catalog_parse_snapshot(const std::string&);
};
CatalogSnapshot import_catalog(const std::filesystem::path& path);
std::string catalog_sha256(const std::string& bytes);
#ifdef ETHERMO_CATALOG_TESTING
namespace catalog_test {
std::string sha256(const std::string& bytes);
CatalogSnapshot parse_snapshot(const std::string& bytes);
std::string capture(const std::filesystem::path& path);
void set_pre_open_guard(bool enabled);
void reset_open_count();
std::size_t open_count();
}
#endif
}
