#pragma once
#include "nozzle.hpp"
#include <functional>

namespace ethermo {
// The ordinary P,S solver retains fixed gases in every equilibrium probe.
PSResult solve_fixed_nozzle_ps(PSRequest,const std::vector<Species>&,InverseDomain);
struct NozzlePhaseEdge;
struct FrozenPathCondensate final : std::runtime_error {
    using std::runtime_error::runtime_error;
};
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
                        const Selection& select,bool automatic_bounds,bool throat,double* frozen_sound=nullptr);
    const NozzlePhaseEdge* cooling_edge{}; // Valid for this chamber and all its pressure probes.
    bool allow_condensation{}; // A gas inlet may reach saturation before the selected section.
    bool incomp_overlay{}; // Incomp END only, after the composition freezes.
    const char* mode_label{"Frex"};
    bool narrow_phase_brackets{}; // Refine P,S near phase changes before checking the selected path.
};
}
