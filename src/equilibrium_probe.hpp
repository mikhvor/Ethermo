#pragma once
#include "thermo.hpp"

namespace ethermo::detail {

enum class PhaseTrial;

// One instance per open temperature interval, with fixed feed, pressure
// and candidates. Reuse only the choice of initial guess, never a state.
class EquilibriumProbe {
public:
    Result operator()(const Request&,const std::vector<Species>&);
private:
    std::optional<PhaseTrial> preferred;
};

} // namespace ethermo::detail
