#pragma once
#include "nozzle.hpp"
namespace ethermo {
// Pure condensed phases; gas volume only; not NoSol. KKT residual is reported
// by the equilibrium solvers and is not independently reconstructed here.
NozzleResult solve_nozzle_pure_condensed(const NozzleRequest&,const std::vector<Species>&);
}
