#pragma once

#include "elements.hpp"
#include <array>
#include <optional>
#include <string>
#include <vector>

namespace ethermo {

struct MaterialMixtureComponent {
    std::string id;
    double mass_fraction;
};

// Metadata describes the supplied material input, not a NASA9 species.
struct MaterialCatalogEntry {
    std::string id;
    bool mixture;
    ElementVector atoms; // only for formula entries
    std::vector<MaterialMixtureComponent> components;
    std::optional<double> enthalpy_kJ_kg;
    std::string phase;
    std::optional<std::string> enthalpy_phase;
    std::string source;
    std::string license;
};

// The returned immutable catalog has process lifetime.
const std::vector<MaterialCatalogEntry>& material_catalog();

} // namespace ethermo
