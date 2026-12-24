#pragma once
#include "ideal_equilibrium.hpp"
#include <functional>
#include <optional>

namespace ethermo {
struct MXPressureResolutionError final : TPNumericalError {
    MXPressureResolutionError():TPNumericalError("Ideal V,T pressure bracket exhausted") {}
};
// V is approximated by the ideal-gas volume; condensed volumes are unknown.
// Finds P from Vgas(P)=V, with the same phase groups as solve_ideal_tp.
struct IdealTVRequest {
    double temperature_K{}, volume_m3{};
    ElementVector element_moles{};
    std::vector<std::string> gas_species;
    std::vector<std::vector<std::string>> condensed_groups;
    const CalculationBudget* budget{};
    const detail::FixedPhaseFeed* pinned_feed{};
    bool allow_negligible_traces{};
};
IdealTPResult solve_ideal_tv(const IdealTVRequest&, const std::vector<Species>&);
// Each pressure probe balances the ionized gas against neutral phase groups.
IdealTPResult solve_ion_ideal_tv(const IdealTVRequest&, const std::vector<Species>&);
// The request carries the free inventory. Each pressure probe includes
// all fixed gases and solves for the electron amount with them present.
IdealTPResult solve_ion_ideal_tv(const IdealTVRequest&,const std::vector<Species>&,
                                const std::vector<std::pair<std::string,double>>& fixed,
                                const ElementVector& total);
namespace detail {
// Recover a singular pressure probe with a separately verified TP
// state at that same pressure. All volume and EOS checks still apply.
using MXPressureRetry=std::function<std::optional<IdealTPResult>(const IdealTPRequest&)>;
IdealTPResult solve_mx_tv_with_retry(const IdealTVRequest&,const std::vector<Species>&,
                                     bool ionized,const MXPressureRetry&);
// An ionized gas in equilibrium with individual pure phases. No MX groups.
IdealTPResult solve_ion_pure_tv(const IdealTVRequest&, const std::vector<Species>&);
}
}
