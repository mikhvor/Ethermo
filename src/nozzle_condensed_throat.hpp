#pragma once
#include "nozzle_throat.hpp"

namespace ethermo {
struct FrozenSearch;
// Local maximum in a homogeneous gas/pure-condensed equilibrium model.
// Condensed volume is neglected and all phases have the same velocity.
// The reported sound speed is the effective equilibrium derivative of that
// model, not a validated acoustic speed of a real two-phase flow.
NozzleThroatResult solve_nozzle_condensed_throat(const NozzleRequest&,
                                                 const std::vector<Species>&,FrozenSearch* = nullptr);
NozzleThroatResult solve_nozzle_condensed_throat_strict(const NozzleRequest&,
                                                 const std::vector<Species>&, ThroatTrace&, FrozenSearch* = nullptr);
}
