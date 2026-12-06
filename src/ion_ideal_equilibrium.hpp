#pragma once
#include "ideal_equilibrium.hpp"
namespace ethermo {
struct IonGasMember { std::vector<double> atoms; int charge{}; double g_rt{}; };
struct IonGasEvaluation { double potential{}, log_z{}; std::vector<double> log_fractions, mean_atoms; std::vector<std::vector<double>> covariance; };
IonGasEvaluation evaluate_neutral_gas(const std::vector<IonGasMember>&,const std::vector<double>&,const CalculationBudget* budget=nullptr);
IdealTPResult solve_ion_ideal_tp(const IdealTPRequest&,const std::vector<Species>&);
}
