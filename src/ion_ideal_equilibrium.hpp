#pragma once
#include "ideal_equilibrium.hpp"
namespace ethermo {
struct IonGasMember { std::vector<double> atoms; int charge{}; double g_rt{}; };
// The absent-gas test needs the electroneutral partition sum and log
// weights. Its charge covariance may be too small to represent.
double neutral_gas_log_z(const std::vector<IonGasMember>&,const std::vector<double>&,
                         const CalculationBudget*,std::vector<double>& log_weights);
struct IonGasEvaluation { double potential{}, log_z{}; std::vector<double> log_fractions, mean_atoms; std::vector<std::vector<double>> covariance; };
IonGasEvaluation evaluate_neutral_gas(const std::vector<IonGasMember>&,const std::vector<double>&,const CalculationBudget* budget=nullptr);
IdealTPResult solve_ion_ideal_tp(const IdealTPRequest&,const std::vector<Species>&);
}
