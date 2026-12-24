#pragma once
#include "nozzle.hpp"
#include <functional>

namespace ethermo {
// Owned by one DOS nozzle calculation, shared by its pressure probes.
struct FrozenSearch {
    std::vector<std::string>& warnings;
    // A lower, disconnected fit cannot invalidate a warmer path.
    // The floor applies only until the gas composition freezes.
    double equilibrium_floor_K{};
    void warn(std::string message);
    using Selection=std::function<std::vector<std::string>(double,double)>;
    HPResult chamber(const HPRequest&,const std::vector<Species>&,const Selection& select={});
    PSResult equilibrium(const PSRequest&,const std::vector<Species>&);
    // A gas-only estimate is provisional until the equilibrium including
    // all compatible phases agrees on the path from the chamber.
    void check_gas_path(NozzleRequest,const NozzleResult&,const std::vector<Species>&,
                        const Selection& select,bool automatic_bounds,bool throat);
    bool incomp_overlay{}; // Incomp END only, after the composition freezes.
};
}
