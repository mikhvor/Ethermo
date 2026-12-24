#pragma once
#include "condensed_tp.hpp"

namespace ethermo::detail {

// Reduce compatible neutral candidates for pure-phase retries. Return
// the excluded rows so the result still accounts for every candidate.
std::vector<const Species*> reduce_neutral_candidates(const ElementVector& feed,
    std::vector<const Species*>& gases,std::vector<const Species*>& solids,const CalculationBudget* budget);

struct PairedPhase {
    std::size_t row;
    double target;
    std::vector<double> difference,solid_difference;
    std::vector<double> direction{};
};

// Recompute the signed balance from the original input before subtraction
// of FIX could lose a small excess to rounding.
double fixed_feed_target(const std::vector<double>& direction,const Request& original,
                         const std::vector<int>& active,
                         const std::vector<std::pair<const Species*,double>>& fixed,double charge_factor=0);

// A fixed electron may leave the charge row in the span of the elemental
// rows. Prove the relation using integral stoichiometry before dropping it
// from Newton's system. Include even the currently inactive condensates.
bool redundant_charge(const Request& original,const std::vector<int>& active,std::size_t rank,
                      const std::vector<const Species*>& gases,const std::vector<const Species*>& solids,
                      const std::vector<std::pair<const Species*,double>>& fixed,double fixed_charge);

// For an already computed trial, only accept the original target when it
// agrees with the one used to obtain that trial.
bool reconcile_fixed_feed(PairedPhase&,const Request& original,const std::vector<int>& active,
                          const std::vector<std::pair<const Species*,double>>& fixed);

// Rows orthogonal to the active solids determine the gas composition.
// Each remaining row isolates exactly one active solid for refinement.
struct PhaseBalances {
    std::vector<PairedPhase> vapor,condensed;

    // At fixed pressure the amount of vapor must be determined by the feed.
    bool determines_vapor() const;
    // A vapor balance can force a unique additional solid to be present.
    std::optional<std::size_t> required_solid() const;
    // Each positive bound identifies the active solid exhausted there.
    struct VaporBound { std::size_t phase_index; double moles; };
    struct VaporBounds { VaporBound upper, lower; };
    VaporBounds vapor_bounds(const std::vector<double>& fractions,
                             const std::vector<std::size_t>& phases) const;
    bool exchange(std::size_t entering,std::vector<std::size_t>& phases,
                  std::vector<double>& state,std::size_t start) const;
};

// For MX the equilibrium solver sees only the remaining inventory.
// Keep the original quantities available for signed trace balances.
struct FixedPhaseFeed {
    Request original;
    std::vector<std::pair<const Species*,double>> fixed;
};
enum class PhaseBalanceMode { solve, verify };
PhaseBalances phase_balances(const Request&,const std::vector<int>& active,
                             PhaseCandidates gases,PhaseCandidates solids,
                             const std::vector<std::size_t>& phases,
                             const std::vector<double>& weights,PhaseBalanceMode mode=PhaseBalanceMode::solve,
                             const FixedPhaseFeed* pinned_feed=nullptr);

} // namespace ethermo::detail
