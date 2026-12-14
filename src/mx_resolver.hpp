#pragma once
#include "dos_parser.hpp"

namespace ethermo {
// A diagnostic requests one coherent NASA calculation for the whole job.
std::string mx_catalog_gap(const DosJob&,const DosOptions&,const std::vector<ElementVector>& feeds,
                           const CalculationBudget*);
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
