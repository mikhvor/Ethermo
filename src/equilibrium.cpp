#include "thermo.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {

using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;

Vector linear_solve(Matrix a, Vector b) {
    const size_t n = b.size();
    for (size_t j = 0; j < n; ++j) {
        size_t pivot = j;
        for (size_t i = j + 1; i < n; ++i)
            if (std::abs(a[i][j]) > std::abs(a[pivot][j])) pivot = i;
        if (!std::isfinite(a[pivot][j]) || std::abs(a[pivot][j]) < 1e-15)
            throw std::runtime_error("Numerically singular equilibrium system; solution was not established");
        std::swap(a[pivot], a[j]);
        std::swap(b[pivot], b[j]);
        for (size_t i = j + 1; i < n; ++i) {
            const double factor = a[i][j]/a[j][j];
            for (size_t k = j; k < n; ++k) a[i][k] -= factor*a[j][k];
            b[i] -= factor*b[j];
        }
    }
    Vector x(n);
    for (size_t i = n; i-- > 0;) {
        double value = b[i];
        for (size_t j = i + 1; j < n; ++j) value -= a[i][j]*x[j];
        x[i] = value/a[i][i];
        if (!std::isfinite(x[i])) throw std::runtime_error("Non-finite equilibrium step");
    }
    return x;
}

struct Model {
    const Request& req;
    std::vector<int> active_elements;
    std::vector<const Species*> gases;
    std::vector<const Species*> solids;
    Vector gas_g;
    Vector solid_g;
    double scale;
};

struct Evaluation {
    Vector residual;
    Matrix jacobian;
    Vector fractions;
    double gas_moles;
};

double max_abs(const Vector& v) {
    double result = 0;
    for (double x : v) result = std::max(result, std::abs(x));
    return result;
}

Evaluation evaluate(const Model& model, const std::vector<size_t>& phases, const Vector& x) {
    const size_t m = model.active_elements.size(), size = m + 1 + phases.size();
    const double ng = std::exp(x[m]);
    if (!std::isfinite(ng) || ng <= 0) throw std::runtime_error("Gas amount outside numerical range");
    Vector logweights(model.gases.size());
    double max_log = -std::numeric_limits<double>::infinity();
    for (size_t s = 0; s < model.gases.size(); ++s) {
        double value = -model.gas_g[s];
        for (size_t i = 0; i < m; ++i) value += model.gases[s]->atoms[model.active_elements[i]]*x[i];
        logweights[s] = value;
        max_log = std::max(max_log, value);
    }
    double sum = 0;
    for (double value : logweights) sum += std::exp(value - max_log);
    if (!std::isfinite(sum) || sum <= 0) throw std::runtime_error("Gas composition outside numerical range");
    const double logz = max_log + std::log(sum);
    Vector fractions(logweights.size()), mean(m, 0.0);
    for (size_t s = 0; s < fractions.size(); ++s) {
        fractions[s] = std::exp(logweights[s] - logz);
        if (fractions[s] == 0) throw std::runtime_error("Gas species fraction underflow; no validated result");
        for (size_t i = 0; i < m; ++i)
            mean[i] += fractions[s]*model.gases[s]->atoms[model.active_elements[i]];
    }
    Evaluation out{Vector(size, 0), Matrix(size, Vector(size, 0)), fractions, ng};
    for (size_t i = 0; i < m; ++i) {
        const int e = model.active_elements[i];
        const double b = model.req.element_moles[e];
        double amount = ng*mean[i];
        for (size_t k = 0; k < phases.size(); ++k)
            amount += x[m+1+k]*model.scale*model.solids[phases[k]]->atoms[e];
        out.residual[i] = (amount-b)/b;
        out.jacobian[i][m] = ng*mean[i]/b;
        for (size_t k = 0; k < phases.size(); ++k)
            out.jacobian[i][m+1+k] = model.scale*model.solids[phases[k]]->atoms[e]/b;
        for (size_t j = 0; j < m; ++j) {
            double moment = 0;
            for (size_t s = 0; s < fractions.size(); ++s)
                moment += fractions[s]*model.gases[s]->atoms[e]*model.gases[s]->atoms[model.active_elements[j]];
            out.jacobian[i][j] = ng*(moment-mean[i]*mean[j])/b;
        }
    }
    out.residual[m] = logz - (std::log(model.req.pressure_Pa) - std::log(standard_pressure));
    for (size_t i = 0; i < m; ++i) out.jacobian[m][i] = mean[i];
    for (size_t k = 0; k < phases.size(); ++k) {
        const Species& solid = *model.solids[phases[k]];
        double r = model.solid_g[phases[k]];
        for (size_t i = 0; i < m; ++i) {
            r -= solid.atoms[model.active_elements[i]]*x[i];
            out.jacobian[m+1+k][i] = -solid.atoms[model.active_elements[i]];
        }
        out.residual[m+1+k] = r;
    }
    return out;
}

double solid_residual(const Model& model, size_t index, const Vector& x) {
    double r = model.solid_g[index];
    for (size_t i = 0; i < model.active_elements.size(); ++i)
        r -= model.solids[index]->atoms[model.active_elements[i]]*x[i];
    return r;
}

} // namespace

Result solve(const Request& req, const std::vector<Species>& data) {
    return solve_with_iteration_limit(req, data, 1000);
}

Result solve_with_iteration_limit(const Request& req, const std::vector<Species>& data,
                                  unsigned max_iterations) {
    if (!std::isfinite(req.temperature_K) || req.temperature_K <= 0 ||
        !std::isfinite(req.pressure_Pa) || req.pressure_Pa <= 0)
        throw std::runtime_error("Temperature and pressure must be finite and positive");
    if (req.candidates.empty()) throw std::runtime_error("Provide at least one candidate species");
    Model model{req, {}, {}, {}, {}, {}, 0};
    for (size_t e = 0; e < 4; ++e) {
        const double b = req.element_moles[e];
        if (!std::isfinite(b) || b < 0 || (b > 0 && b < 1e-12))
            throw std::runtime_error("Element amounts must be finite and nonnegative; positive amounts must be >= 1e-12 mol");
        if (b > 0) model.active_elements.push_back(static_cast<int>(e));
        model.scale = std::max(model.scale, b);
    }
    if (model.active_elements.empty()) throw std::runtime_error("Element balance is empty");
    std::set<std::string> seen;
    for (const auto& name : req.candidates) {
        if (!seen.insert(name).second) throw std::runtime_error("Duplicate candidate: " + name);
        const Species& s = find_species(data, name);
        bool incompatible = false;
        bool has_atoms = false;
        for (size_t e = 0; e < 4; ++e) {
            if (!std::isfinite(s.atoms[e]) || s.atoms[e] < 0) throw std::runtime_error("Invalid species composition: " + name);
            if (s.atoms[e] > 0) has_atoms = true;
            if (req.element_moles[e] == 0 && s.atoms[e] > 0) incompatible = true;
        }
        if (!has_atoms) throw std::runtime_error("Species has no element composition: " + name);
        if (incompatible) continue;
        const double g = nasa_properties(s, req.temperature_K).g_rt;
        if (s.condensed) { model.solids.push_back(&s); model.solid_g.push_back(g); }
        else { model.gases.push_back(&s); model.gas_g.push_back(g); }
    }
    if (model.gases.empty()) throw std::runtime_error("No compatible gas phase; fully condensed systems are not supported");
    // Drop linearly dependent element equations from the Newton system.  All
    // original balances are still checked after solving, so inconsistent
    // dependent balances cannot be accepted as a solution.
    std::vector<Vector> basis;
    std::vector<int> independent;
    for (int element : model.active_elements) {
        Vector row;
        for (const auto* gas : model.gases) row.push_back(gas->atoms[element]);
        for (const auto* solid : model.solids) row.push_back(solid->atoms[element]);
        double original = 0;
        for (double v : row) original += v*v;
        for (const auto& b : basis) {
            double projection = 0;
            for (size_t i = 0; i < row.size(); ++i) projection += row[i]*b[i];
            for (size_t i = 0; i < row.size(); ++i) row[i] -= projection*b[i];
        }
        double length = 0;
        for (double v : row) length += v*v;
        if (length > std::max(1.0, original)*1e-24) {
            length = std::sqrt(length);
            for (double& v : row) v /= length;
            basis.push_back(std::move(row));
            independent.push_back(element);
        }
    }
    if (independent.empty()) throw std::runtime_error("Numerically rank-deficient candidate composition; solution was not established");
    model.active_elements = std::move(independent);
    const size_t m = model.active_elements.size();
    // Fit initial element potentials to comparable gas weights (least squares).
    Matrix normal(m, Vector(m, 0));
    Vector right(m, 0);
    const double goal = std::log(req.pressure_Pa) - std::log(standard_pressure)
                        - std::log(static_cast<double>(model.gases.size()));
    for (size_t s = 0; s < model.gases.size(); ++s) {
        for (size_t i = 0; i < m; ++i) {
            double ai = model.gases[s]->atoms[model.active_elements[i]];
            right[i] += ai*(model.gas_g[s] + goal);
            for (size_t j = 0; j < m; ++j)
                normal[i][j] += ai*model.gases[s]->atoms[model.active_elements[j]];
        }
    }
    for (size_t s = 0; s < model.solids.size(); ++s) {
        for (size_t i = 0; i < m; ++i) {
            const double ai = model.solids[s]->atoms[model.active_elements[i]];
            right[i] += ai*model.solid_g[s];
            for (size_t j = 0; j < m; ++j)
                normal[i][j] += ai*model.solids[s]->atoms[model.active_elements[j]];
        }
    }
    Vector x = linear_solve(normal, right);
    x.push_back(std::log(model.scale));
    std::vector<size_t> phases;
    // The gas-only balances may be infeasible even when a condensed phase makes
    // the complete problem feasible (for example carbon-rich CO + graphite).
    // Start the sole supported condensed phase active, then remove it if the
    // computed phase amount is negative and resolve the complete KKT system.
    if (model.solids.size() == 1) { phases.push_back(0); x.push_back(0.1); }
    unsigned iterations = 0;
    Evaluation state;
    for (;;) {
        bool converged = false;
        while (iterations < max_iterations) {
            ++iterations;
            state = evaluate(model, phases, x);
            const double norm = max_abs(state.residual);
            if (norm < 1e-11) { converged = true; break; }
            Vector rhs = state.residual;
            for (double& value : rhs) value = -value;
            Vector step = linear_solve(state.jacobian, rhs);
            bool accepted = false;
            // Element potentials and log(gas moles) are dimensionless.  Each
            // condensed variable is n_phase/max(element_moles), so it too is
            // dimensionless: cap its scaled step, not the physical amount.
            // This prevents a large Newton step collapsing trace species even
            // when the residual norm happens to decrease at that trial point.
            const double max_step = max_abs(step);
            const double start_alpha = max_step > 2.0 ? 2.0/max_step : 1.0;
            if (!std::isfinite(start_alpha) || start_alpha <= 0)
                throw std::runtime_error("Numerical Newton step outside representable range");
            double alpha = start_alpha;
            for (unsigned backtrack = 0; backtrack <= 20 && alpha > 0; ++backtrack, alpha *= 0.5) {
                Vector candidate = x;
                for (size_t i = 0; i < x.size(); ++i) candidate[i] += alpha*step[i];
                try {
                    Evaluation trial = evaluate(model, phases, candidate);
                    if (max_abs(trial.residual) < norm*(1.0-1e-4*alpha)) {
                        x = std::move(candidate); accepted = true; break;
                    }
                } catch (const std::runtime_error&) {
                    // Out-of-range trial step is rejected; it is never returned as a result.
                }
            }
            if (!accepted) throw std::runtime_error("Equilibrium Newton iteration failed to decrease residual");
        }
        if (!converged) throw std::runtime_error("Equilibrium did not converge within " +
                                                std::to_string(max_iterations) + " iterations");
        bool removed = false;
        for (size_t k = 0; k < phases.size(); ++k) {
            // Strictly positive condensed amounts are active; zero is inactive.
            if (x[m+1+k] <= 0) {
                phases.erase(phases.begin()+static_cast<std::ptrdiff_t>(k));
                x.erase(x.begin()+static_cast<std::ptrdiff_t>(m+1+k));
                removed = true; break;
            }
        }
        if (removed) continue;
        size_t add = model.solids.size();
        double most_negative = -1e-8;
        for (size_t i = 0; i < model.solids.size(); ++i) {
            if (std::find(phases.begin(), phases.end(), i) != phases.end()) continue;
            const double r = solid_residual(model, i, x);
            if (r < most_negative) { most_negative = r; add = i; }
        }
        if (add == model.solids.size()) break;
        phases.push_back(add); x.push_back(0.0);
    }
    Result result{req.temperature_K, req.pressure_Pa, {}, {}, 0.0, iterations, {}};
    for (size_t s = 0; s < model.gases.size(); ++s)
        result.amounts.push_back({model.gases[s]->name, false, state.gas_moles*state.fractions[s]});
    for (size_t i = 0; i < model.solids.size(); ++i) {
        const auto it = std::find(phases.begin(), phases.end(), i);
        const double n = it == phases.end() ? 0.0 : model.scale*x[m+1+static_cast<size_t>(it-phases.begin())];
        result.amounts.push_back({model.solids[i]->name, true, n});
        const double r = solid_residual(model, i, x);
        result.max_kkt_residual = std::max(result.max_kkt_residual,
            it == phases.end() ? std::max(0.0, -r) : std::abs(r));
    }
    result.max_kkt_residual = std::max(result.max_kkt_residual, std::abs(state.residual[m]));
    for (size_t e = 0; e < 4; ++e) {
        double total = 0;
        for (const auto& amount : result.amounts) {
            if (!std::isfinite(amount.moles) || amount.moles < 0) throw std::runtime_error("Invalid equilibrium amount");
            total += amount.moles*find_species(data, amount.name).atoms[e];
        }
        result.element_residuals_mol[e] = total - req.element_moles[e];
        const double tol = req.element_moles[e] > 0 ? req.element_moles[e]*1e-9 : 1e-15;
        if (std::abs(result.element_residuals_mol[e]) > tol) throw std::runtime_error("Element balance failed verification");
    }
    if (result.max_kkt_residual > 1e-8) throw std::runtime_error("Phase stability failed verification");

    // Frozen composition: all properties are extensive for the input amounts.
    // Gas entropy includes mixing and the pressure correction to p° = 1 bar;
    // pure condensed phases use their standard-state data with negligible volume.
    const double log_pressure = std::log(req.pressure_Pa) - std::log(standard_pressure);
    for (size_t s = 0; s < model.gases.size(); ++s) {
        const double n = result.amounts[s].moles;
        if (n == 0) continue; // lim n*log(n) = 0
        const auto p = nasa_properties(*model.gases[s], req.temperature_K);
        result.properties.enthalpy_J += n*p.h_J_mol;
        result.properties.entropy_J_per_K += n*(p.s_J_mol_K - gas_constant*
                                                (std::log(state.fractions[s])+log_pressure));
        result.properties.frozen_heat_capacity_J_per_K += n*p.cp_J_mol_K;
    }
    for (size_t s = 0; s < model.solids.size(); ++s) {
        const double n = result.amounts[model.gases.size()+s].moles;
        if (n == 0) continue;
        const auto p = nasa_properties(*model.solids[s], req.temperature_K);
        result.properties.enthalpy_J += n*p.h_J_mol;
        result.properties.entropy_J_per_K += n*p.s_J_mol_K;
        result.properties.frozen_heat_capacity_J_per_K += n*p.cp_J_mol_K;
    }
    result.properties.gibbs_energy_J = result.properties.enthalpy_J - req.temperature_K*result.properties.entropy_J_per_K;
    result.properties.ideal_gas_volume_m3 = (state.gas_moles/req.pressure_Pa)*gas_constant*req.temperature_K;
    const auto& p = result.properties;
    if (!std::isfinite(p.enthalpy_J) || !std::isfinite(p.entropy_J_per_K) ||
        !std::isfinite(p.gibbs_energy_J) || !std::isfinite(p.frozen_heat_capacity_J_per_K) ||
        !std::isfinite(p.ideal_gas_volume_m3) || p.ideal_gas_volume_m3 <= 0)
        throw std::runtime_error("Non-finite or invalid mixture properties");
    return result;
}

std::string json(const Result& result) {
    std::ostringstream out;
    out << std::setprecision(17) << "{\"temperature_K\":" << result.temperature_K
        << ",\"pressure_Pa\":" << result.pressure_Pa << ",\"amount_unit\":\"mol\",\"species\":[";
    for (size_t i = 0; i < result.amounts.size(); ++i) {
        if (i) out << ',';
        const auto& a = result.amounts[i];
        out << "{\"name\":\"" << a.name << "\",\"phase\":\"" << (a.condensed ? "condensed" : "gas")
            << "\",\"amount_mol\":" << a.moles << '}';
    }
    out << "],\"element_residuals_mol\":{";
    for (size_t i = 0; i < 4; ++i) {
        if (i) out << ',';
        out << '"' << elements[i] << "\":" << result.element_residuals_mol[i];
    }
    const auto& p = result.properties;
    out << "},\"properties\":{\"enthalpy_J\":" << p.enthalpy_J
        << ",\"entropy_J_per_K\":" << p.entropy_J_per_K
        << ",\"gibbs_energy_J\":" << p.gibbs_energy_J
        << ",\"frozen_heat_capacity_J_per_K\":" << p.frozen_heat_capacity_J_per_K
        << ",\"ideal_gas_volume_m3\":" << p.ideal_gas_volume_m3 << "}"
        << ",\"max_kkt_residual\":" << result.max_kkt_residual
        << ",\"phase_activity_threshold_mol\":0,\"model\":\"ideal-gas-pure-condensed\",\"iterations\":" << result.iterations << '}';
    return out.str();
}

} // namespace ethermo
