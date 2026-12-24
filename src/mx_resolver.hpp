#pragma once
#include "dos_parser.hpp"
#include <set>

namespace ethermo {
// Only free atoms can form a solution. Fixed species retain their own
// thermodynamic rows even after the corresponding atoms are exhausted.
struct MXCatalogScope {
    std::vector<ElementVector> free_feeds;
    std::set<std::string> inactive;
};
// Check the selected temperature, or the complete range for an inverse search.
std::string mx_catalog_gap(const DosJob&,const DosOptions&,const MXCatalogScope&,
                           const CalculationBudget*,std::optional<double> direct_temperature = {});
std::optional<double> mx_alkali_search_limit(const DosJob&,const DosOptions&,
        const MXCatalogScope&,const CalculationBudget*);
// Resolution is only valid at the supplied temperature. Names refer to the
// caller-owned species catalog; grouped species replace their pure phases.
struct ResolvedDosMixture { unsigned id{}; std::vector<std::string> species; };
struct ResolvedDosMixtures {
    std::vector<ResolvedDosMixture> mixtures;
    std::vector<std::string> pure_candidates;
    std::vector<std::string> warnings;
    std::vector<std::pair<std::string,std::string>> source_to_catalog;
};
ResolvedDosMixtures resolve_dos_mixtures(const DosJob& job, double temperature_K,
    const ElementVector& active_elements, const std::vector<std::string>& candidates,
    const std::vector<Species>& data, const CalculationBudget* budget=nullptr,
    bool allow_nonideal=false);
}
