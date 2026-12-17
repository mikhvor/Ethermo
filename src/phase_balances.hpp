#pragma once
#include "condensed_tp.hpp"

namespace ethermo::detail {

struct PairedPhase {
    std::size_t row;
    double target;
    std::vector<double> difference,solid_difference;
    std::vector<double> direction{};
};

// Recompute the signed balance from the original input before subtraction
// of FIX could lose a small excess to rounding.
bool reconcile_fixed_feed(PairedPhase&,const Request& original,const std::vector<int>& active,
                          const std::vector<std::pair<const Species*,double>>& fixed);

// Rows orthogonal to the active solids determine the gas composition.
// Each remaining row isolates exactly one active solid for refinement.
struct PhaseBalances {
    std::vector<PairedPhase> vapor,condensed;

    // At fixed pressure the amount of vapor must be determined by the feed.
    bool determines_vapor() const;
    std::pair<std::size_t,double> limiting_solid(const std::vector<double>& fractions,
                                                 const std::vector<std::size_t>& phases) const;
    bool exchange(std::size_t entering,std::vector<std::size_t>& phases,
                  std::vector<double>& state,std::size_t start) const;
};

PhaseBalances phase_balances(const Request&,const std::vector<int>& active,
                             PhaseCandidates gases,PhaseCandidates solids,
                             const std::vector<std::size_t>& phases,
                             const std::vector<double>& weights);

} // namespace ethermo::detail
