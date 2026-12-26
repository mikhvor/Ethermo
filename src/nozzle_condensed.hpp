#pragma once
#include "nozzle.hpp"
namespace ethermo {
struct FrozenSearch;
// Pure condensed phases; gas volume only. KKT residual is reported
// by the equilibrium solvers and is not independently reconstructed here.
double verify_condensed_nozzle_equilibrium(const Result&,const Request&,const std::vector<Species>&,const CalculationBudget*);
// One checked table edge. Above it only the chamber gases are available.
// A finite amount at the edge prevents extending the path to lower T.
struct NozzlePhaseEdge {
    Result state;
    std::vector<std::string> candidates;
    std::string phases;
    bool active{};
    double error_J{};
};
std::optional<NozzlePhaseEdge> nozzle_phase_edge(Request,const Result&,double,
        const std::vector<std::string>&,const std::vector<Species>&);
// Check the selected isentrope, including phase continuity and fit joins.
void verify_condensed_section_path(Request,NozzleResult&,const std::vector<Species>&,const char* mode,
                                    const NozzlePhaseEdge* edge=nullptr);
// The continuous fits have passed preflight_pure_ps. Only run this for
// the selected throat or outlet, not for every trial pressure.
void verify_nosol_nozzle_path(const Request&,const NozzleResult&,const std::vector<Species>&);
NozzleResult solve_nozzle_pure_condensed(const NozzleRequest&,const std::vector<Species>&,FrozenSearch* = nullptr);
}
