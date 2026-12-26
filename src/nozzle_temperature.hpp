#pragma once
#include "nozzle_condensed.hpp"
#include "nozzle_saturation.hpp"
#include "vs.hpp"
#include <functional>

namespace ethermo {
// The ordinary P,S solver retains fixed gases in every equilibrium probe.
PSResult solve_fixed_nozzle_ps(PSRequest,const std::vector<Species>&,InverseDomain);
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
    UVResult chamber(const UVRequest&,const std::vector<Species>&,const Selection&);
    VSResult chamber(const VSRequest&,const std::vector<Species>&,const Selection&);
    PSResult chamber(const PSRequest&,const std::vector<Species>&,const Selection&);
    PSResult equilibrium(const PSRequest&,const std::vector<Species>&);
    // A gas-only estimate is provisional until the equilibrium including
    // all compatible phases agrees on the path from the chamber.
    void check_gas_path(NozzleRequest,const NozzleResult&,const std::vector<Species>&,
                        const Selection& select,bool automatic_bounds,bool throat,double* frozen_sound=nullptr);
    // In descending temperature order. Each new table joins the model
    // at its inclusive upper bound and stays in the colder intervals.
    std::vector<NozzlePhaseEdge> cooling_edges;
    const NozzlePhaseEdge* edge_at(double t) const {
        for(auto it=cooling_edges.rbegin();it!=cooling_edges.rend();++it)
            if(t<=it->state.temperature_K)return &*it;
        return nullptr;
    }
    bool allow_condensation{}; // A gas inlet may reach saturation before the selected section.
    bool incomp_overlay{}; // Incomp END only, after the composition freezes.
    const char* mode_label{"Frex"};
    bool narrow_phase_brackets{}; // Refine P,S near phase changes before checking the selected path.
    // P and T alone do not specify a saturated liquid/vapor split.
    NozzleSaturation saturation{};
    Result inlet_state(const Request& q,const std::vector<Species>& data) const {
        return saturation.chamber ? *saturation.chamber : solve(q,data);
    }
};
}
