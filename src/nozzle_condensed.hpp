#pragma once
#include "nozzle.hpp"
namespace ethermo {
struct FrozenSearch;
// Pure condensed phases; gas volume only; not NoSol. KKT residual is reported
// by the equilibrium solvers and is not independently reconstructed here.
double verify_condensed_nozzle_equilibrium(const Result&,const Request&,const std::vector<Species>&,const CalculationBudget*);
NozzleResult solve_nozzle_pure_condensed(const NozzleRequest&,const std::vector<Species>&,FrozenSearch* = nullptr);
}
