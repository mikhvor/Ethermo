#pragma once

#include "thermo.hpp"

namespace ethermo {
class CalculationBudget;

// Experimental constant-Cp continuation; it is not the ASTRA algorithm.
enum class NoSolDataErrorKind { invalid_input, malformed_catalog, missing_liquid, ambiguous_liquid, incomplete_coverage, numerical_failure };
struct NoSolDataError : std::runtime_error {
    NoSolDataErrorKind kind;
    NoSolDataError(NoSolDataErrorKind kind, const std::string& message);
};
struct NoSolPhaseMapping {
    std::string solid_name;
    std::string liquid_name;
};
struct NoSolExtrapolation {
    std::string liquid_name;
    double original_minimum_K;
    double extrapolated_minimum_K;
};
struct NoSolCarbonModel {
    std::string source;
    std::string source_sha256;
    std::string license;
    double anchor_K{}, minimum_K{}, maximum_K{};
    double anchor_h_J_mol{}, anchor_s_J_mol_K{}, anchor_cp_J_mol_K{};
};
inline constexpr double nosol_carbon_minimum_K = 200.0;
inline constexpr double nosol_carbon_maximum_K = 6000.0;
struct NoSolCarbonOptions {
    bool enable_builtin_carbon_liquid{};
    // Must include the complete requested range when the optional model is used.
    double maximum_K{};
};
struct NoSolData {
    std::vector<Species> species;
    std::vector<NoSolPhaseMapping> mappings;
    std::vector<NoSolExtrapolation> extrapolations;
    std::optional<NoSolCarbonModel> carbon_model;
    std::string model = "experimental constant-Cp NASA9 continuation; not verified against ASTRA; source Cp is checked only at interval endpoints and requested minimum";
};

// Direct jobs filter candidates at each temperature and may omit an
// out-of-range liquid. Other callers require coverage at the minimum.
enum class NoSolCoverage { require_minimum, direct_points };

// A DEL outside the current feed can still name a gas or liquid.
bool is_nosol_product(const Species& species);

// Copies compatible gases and liquids, including ions and the electron. The
// caller is responsible for filtering charged particles in Noion mode. Solids
// are removed only if every one has exactly one matching liquid. The source
// catalog is never modified.
NoSolData make_nosol_data(const ElementVector& inventory, double minimum_K,
                         const std::vector<Species>& catalog,
                         const NoSolCarbonOptions& carbon = {}, const CalculationBudget* budget = nullptr,
                         NoSolCoverage coverage = NoSolCoverage::require_minimum,
                         const std::vector<std::string>& excluded_liquids = {});
}
