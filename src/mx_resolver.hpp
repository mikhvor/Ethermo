#pragma once
#include "dos_parser.hpp"
#include <set>

namespace ethermo {
struct IdealTPRequest;
namespace detail {
// Return the original positions of gases that must be zero so output
// and inverse checks retain the full candidate list.
std::vector<std::pair<std::size_t,Amount>> reduce_mx_gases(IdealTPRequest&,
        const std::vector<Species>&);
}
// Only free atoms can form a solution. Fixed species retain their own
// thermodynamic rows even after the corresponding atoms are exhausted.
struct MXCatalogScope {
    std::vector<ElementVector> free_feeds;
    std::set<std::string> inactive;
    // The merged BAS and Incomp rows, owned by the caller.
    const std::vector<Species>* overlay{};
};
// Remove unavailable, unparameterized extras only when an original
// nonideal group remains binary. The submitted source text is preserved.
std::unique_ptr<DosJob> filter_binary_mx(const DosJob&,const CalculationBudget&);
// A matching Incomp row can supply the properties of a missing BAS
// component. The solution still needs an independently identified phase.
std::string missing_mx_overlay_component(const DosJob&,const ElementVector&,double,const CalculationBudget*);
// Check the selected temperature, or the complete range for an inverse search.
std::string mx_catalog_gap(const DosJob&,const DosOptions&,const MXCatalogScope&,
                           const CalculationBudget*,std::optional<double> direct_temperature = {});
struct MXSearchRange {
    double minimum_K,maximum_K;
};
std::optional<MXSearchRange> mx_alkali_search_limit(const DosJob&,const DosOptions&,
        const MXCatalogScope&,const CalculationBudget*);
// Resolution is only valid at the supplied temperature. Names refer to the
// caller-owned species catalog; grouped species replace their pure phases.
struct ResolvedDosMixture { unsigned id{}; std::vector<std::string> species; };
struct ResolvedDosMixtures {
    std::vector<ResolvedDosMixture> mixtures;
    std::vector<std::string> pure_candidates;
    std::vector<std::string> warnings;
    std::vector<std::pair<std::string,std::string>> source_to_catalog;
    std::vector<std::string> require_absent;
    std::string phase_warning;
};
ResolvedDosMixtures resolve_dos_mixtures(const DosJob& job, double temperature_K,
    const ElementVector& active_elements, const std::vector<std::string>& candidates,
    const std::vector<Species>& data, const CalculationBudget* budget=nullptr,
    bool allow_nonideal=false,std::optional<double> phase_maximum_K={});
}
