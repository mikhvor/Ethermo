#include "mx_volume_inverse.hpp"
#include "fixed_charge_check.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
void checkpoint(const CalculationBudget* b) { if (b) b->checkpoint(); }

void check_range(const Species& s, double lo, double hi) {
    if (s.synthetic || s.intervals.empty()) throw std::runtime_error("MX V inverse requires NASA9 data: " + s.name);
    auto v = s.intervals;
    std::sort(v.begin(), v.end(), [](const Interval& a, const Interval& b) { return a.minimum_K < b.minimum_K; });
    double covered = lo;
    for (size_t i = 0; i < v.size(); ++i) {
        const auto& a = v[i];
        if (!std::isfinite(a.minimum_K) || !std::isfinite(a.maximum_K) || a.minimum_K <= 0 || a.maximum_K <= a.minimum_K ||
            std::any_of(a.coefficients.begin(), a.coefficients.end(), [](double x) { return !std::isfinite(x); }))
            throw std::runtime_error("Invalid MX V inverse NASA9 interval: " + s.name);
        if (i && a.minimum_K < v[i-1].maximum_K && a.minimum_K <= hi && v[i-1].maximum_K >= lo)
            throw std::runtime_error("Overlapping MX V inverse NASA9 intervals: " + s.name);
        if (i && a.minimum_K == v[i-1].maximum_K && crosses_thermo_boundary(s,a.minimum_K,lo,hi)) {
            Species left = s, right = s; left.intervals = {v[i-1]}; right.intervals = {a};
            auto p = nasa_properties(left, a.minimum_K), q = nasa_properties(right, a.minimum_K);
            const double hs = std::max({gas_constant*a.minimum_K, std::abs(p.h_J_mol), std::abs(q.h_J_mol)});
            const double ss = std::max({gas_constant, std::abs(p.s_J_mol_K), std::abs(q.s_J_mol_K)});
            if (!std::isfinite(hs) || !std::isfinite(ss) || std::abs(p.h_J_mol-q.h_J_mol) > 1e-8*hs || std::abs(p.s_J_mol_K-q.s_J_mol_K) > 1e-8*ss)
                throw std::runtime_error("Discontinuous MX V inverse NASA9 data: " + s.name);
        }
        if (covered >= hi || a.maximum_K < covered) continue;
        if (a.minimum_K > covered) throw std::runtime_error("Missing MX V inverse NASA9 data: " + s.name);
        covered = std::max(covered, a.maximum_K);
    }
    if (covered < hi || (lo == hi && !thermo_interval_at(s,lo))) throw std::runtime_error("MX V inverse bracket outside NASA9 data: " + s.name);
}

struct InverseRequest {
    double volume, target, lo, hi;
    const ElementVector& elements;
    const std::vector<std::string>& candidates;
    bool ionized;
    const std::vector<std::pair<std::string,double>>& fixed;
    const CalculationBudget* budget;
    bool entropy, allow_negligible_traces;
};
struct Probe { Result result; double value, scale; std::vector<bool> active; };
struct Answer { Probe probe; std::array<double,2> bracket; unsigned iterations; };

Answer inverse(const InverseRequest& r, const std::vector<Species>& data,
               const std::vector<std::string>& gas, const std::vector<std::vector<std::string>>& groups,
               const std::vector<unsigned>& ids, const std::function<IdealTPResult(double)>& eval, unsigned limit, InverseDomain domain) {
    checkpoint(r.budget);
    if (!r.fixed.empty() || !eval || gas.empty() || groups.size() != ids.size() ||
        !std::isfinite(r.volume) || r.volume <= 0 || !std::isfinite(r.target) || !std::isfinite(r.lo) ||
        !std::isfinite(r.hi) || r.lo <= 0 || !valid_inverse_domain(domain,r.lo,r.hi)) throw std::runtime_error("Invalid MX V inverse request");
    std::vector<std::string> ordered = gas;
    std::vector<size_t> expected(gas.size(), 0);
    std::set<std::string> unique;
    std::set<unsigned> used_ids;
    for (size_t k = 0; k < groups.size(); ++k) {
        if (groups[k].empty() || ids[k] > 2 || (ids[k] == 0 && groups[k].size() != 1) || (ids[k] && !used_ids.insert(ids[k]).second))
            throw std::runtime_error("Invalid MX V inverse phase group");
        for (const auto& n : groups[k]) { ordered.push_back(n); expected.push_back(k+1); }
    }
    const bool solution = std::any_of(ids.begin(), ids.end(), [](unsigned id) { return id != 0; });
    bool electron = false, cation = false;
    for (size_t i = 0; i < ordered.size(); ++i) {
        checkpoint(r.budget);
        if (!unique.insert(ordered[i]).second) throw std::runtime_error("Duplicate MX V inverse species");
        const auto& s = find_species(data, ordered[i]);
        if ((s.charge && (!r.ionized || s.condensed)) || s.condensed != (expected[i] != 0))
            throw std::runtime_error("Invalid MX V inverse phase");
        if (s.name == "e-") {
            if (s.charge != -1 || std::any_of(s.atoms.begin(), s.atoms.end(), [](double n) { return n != 0; }))
                throw std::runtime_error("Invalid MX V inverse electron");
            electron = true;
        }
        cation |= s.charge > 0;
        check_range(s, r.lo, r.hi);
    }
    if (r.ionized && (!electron || !cation)) throw std::runtime_error("Ion MX V inverse requires e- and a cation");
    if (std::set<std::string>(r.candidates.begin(), r.candidates.end()) != unique || r.candidates.size() != unique.size())
        throw std::runtime_error("MX V inverse candidates do not match phase groups");

    auto probe = [&](double t) {
        checkpoint(r.budget); auto raw = eval(t); checkpoint(r.budget); auto& v = raw.result;
        if (v.temperature_K != t || !std::isfinite(v.pressure_Pa) || v.pressure_Pa <= 0 || v.ionized != r.ionized ||
            v.ideal_solution_model != solution || !std::isfinite(v.max_kkt_residual) || v.max_kkt_residual < 0 ||
            v.max_kkt_residual > 1e-8 || v.amounts.size() != ordered.size() || raw.phase_indices != expected)
            throw std::runtime_error("Invalid MX V inverse equilibrium");
        std::vector<double> total(groups.size()+1, 0); ElementVector atoms{};
        double positive = 0, negative = 0;
        for (size_t i = 0; i < ordered.size(); ++i) {
            checkpoint(r.budget); const auto& a = v.amounts[i]; const auto& s = find_species(data, ordered[i]);
            if (a.name != ordered[i] || a.condensed != s.condensed || a.charge != s.charge ||
                a.solution_group != (expected[i] ? ids[expected[i]-1] : 0) || !std::isfinite(a.moles) || a.moles < 0)
                throw std::runtime_error("Invalid MX V inverse amount");
            if (r.ionized && a.trace && (!r.allow_negligible_traces || a.condensed || a.moles != 0 || !std::isfinite(a.log_trace_moles)))
                throw std::runtime_error("Invalid ion MX V inverse trace");
            const double charge = a.moles * s.charge;
            if (charge > 0) positive += charge; else negative -= charge;
            total[expected[i]] += a.moles;
            for (size_t e = 0; e < element_count; ++e) atoms[e] += a.moles*s.atoms[e];
        }
        double atom_sum = 0;
        for (size_t e = 0; e < element_count; ++e) {
            const double b = r.elements[e];
            if (!std::isfinite(b) || b < 0 || !std::isfinite(atoms[e]) || (b == 0 ? atoms[e] != 0 : std::abs(atoms[e]/b-1) > 1e-9))
                throw std::runtime_error("MX V inverse element balance failed");
            atom_sum += b;
        }
        for (double n : total) if (!std::isfinite(n)) throw std::runtime_error("Invalid MX V inverse phase total");
        if (total[0] <= 0) throw std::runtime_error("MX V inverse requires positive gas amount");
        if (r.ionized) {
            detail::verify_ionized_charge(v, positive, negative, r.fixed, r.allow_negligible_traces,
                                          "Ion MX V inverse charge balance failed");
            checkpoint(r.budget);
        }
        const double eos_log = std::log(total[0])+std::log(gas_constant)+std::log(t)-std::log(v.pressure_Pa);
        if (!std::isfinite(eos_log) || std::abs(eos_log-std::log(r.volume)) > 1e-9 ||
            !std::isfinite(v.properties.ideal_gas_volume_m3) || v.properties.ideal_gas_volume_m3 <= 0 ||
            std::abs(std::log(v.properties.ideal_gas_volume_m3)-std::log(r.volume)) > 1e-9)
            throw std::runtime_error("MX V inverse gas equation of state failed");
        double enthalpy = 0, entropy = 0, abs_h = 0, abs_s = 0;
        for (size_t i = 0; i < ordered.size(); ++i) {
            checkpoint(r.budget); const auto& a = v.amounts[i]; if (a.moles == 0) continue;
            const auto phase = expected[i]; if (total[phase] <= 0) throw std::runtime_error("Invalid MX V inverse phase total");
            const auto p = nasa_properties(find_species(data, a.name), t);
            double correction = 0;
            if (phase == 0 || ids[phase-1] != 0) correction = std::log(a.moles)-std::log(total[phase]);
            if (phase == 0) correction += std::log(v.pressure_Pa)-std::log(standard_pressure);
            const double h = a.moles*p.h_J_mol, s = a.moles*(p.s_J_mol_K-gas_constant*correction);
            if (!std::isfinite(h) || !std::isfinite(s)) throw std::runtime_error("Invalid MX V inverse thermodynamic property");
            enthalpy += h; entropy += s; abs_h += std::abs(h); abs_s += std::abs(s);
        }
        const double pv = v.pressure_Pa*r.volume;
        const double hscale = std::max(abs_h, gas_constant*t*atom_sum);
        const double sscale = std::max(abs_s, gas_constant*atom_sum);
        if (!std::isfinite(pv) || !std::isfinite(hscale) || hscale <= 0 || !std::isfinite(sscale) || sscale <= 0 ||
            !std::isfinite(enthalpy) || !std::isfinite(entropy) || !std::isfinite(v.properties.enthalpy_J) ||
            !std::isfinite(v.properties.entropy_J_per_K) || std::abs(enthalpy-v.properties.enthalpy_J) > 1e-9*hscale ||
            std::abs(entropy-v.properties.entropy_J_per_K) > 1e-9*sscale)
            throw std::runtime_error("MX V inverse H/S verification failed");
        const double value = r.entropy ? entropy : enthalpy-pv;
        const double scale = std::max({r.entropy ? sscale : hscale, std::abs(r.target), r.entropy ? 0.0 : std::abs(pv)});
        if (!std::isfinite(value) || !std::isfinite(scale)) throw std::runtime_error("Invalid MX V inverse value");
        std::vector<bool> active; for (double n : total) active.push_back(n > 0);
        v.gas_only_condensed_volume_ignored = true;
        return Probe{std::move(v), value, scale, std::move(active)};
    };
    double lo = r.lo, hi = r.hi;
    auto finish = [&](Probe p, unsigned it) {
        const double t = p.result.temperature_K, delta = std::max((r.hi-r.lo)*1e-4, std::abs(t)*1e-7);
        for (double neighbor : {std::max(r.lo,t-delta), std::min(r.hi,t+delta)}) {
            if (neighbor == t) continue;
            auto adjacent = probe(neighbor);
            if (adjacent.active != p.active || std::abs(adjacent.value-p.value) <= 64*std::numeric_limits<double>::epsilon()*std::max(p.scale,adjacent.scale))
                throw std::runtime_error("MX V inverse local phase or property ambiguity");
        }
        return Answer{std::move(p), {lo,hi}, it};
    };
    constexpr double tol = 1e-10;
    auto a = probe(lo); double fa = a.value-r.target;
    const bool am = std::abs(fa) <= tol*a.scale;
    if (domain == InverseDomain::table_node) {
        if (!am) throw InverseRootNotBracketed("MX V inverse root not bracketed");
        return finish(std::move(a),0);
    }
    auto b = probe(hi); double fb = b.value-r.target;
    if (a.active != b.active) throw std::runtime_error("MX V inverse bracket changes active phases");
    const bool bm = std::abs(fb) <= tol*b.scale;
    if (am && bm) throw std::runtime_error("Ambiguous MX V inverse root");
    if (am) return finish(std::move(a),0);
    if (bm) return finish(std::move(b),0);
    if (!(fa < 0 && fb > 0)) throw InverseRootNotBracketed("MX V inverse root not bracketed");
    for (unsigned i = 1; i <= limit; ++i) {
        checkpoint(r.budget); double t = lo+(hi-lo)/2;
        if (t == lo || t == hi) throw std::runtime_error("MX V inverse bracket exhausted");
        auto p = probe(t); if (p.active != a.active) throw std::runtime_error("MX V inverse bracket changes active phases");
        double f = p.value-r.target;
        if (!std::isfinite(f) || f < fa-tol*p.scale || f > fb+tol*p.scale) throw std::runtime_error("MX V inverse property is not monotonic");
        if (std::abs(f) <= tol*p.scale) return finish(std::move(p),i);
        if (f < 0) { lo=t; fa=f; } else { hi=t; fb=f; }
    }
    throw std::runtime_error("MX V inverse iteration limit");
}
constexpr const char* warning = "MX V inverse approximates total volume by gas volume; condensed volume is unknown. Phase stability, continuity between sampled temperatures, and global uniqueness are not established.";
}

UVResult solve_mx_uv_with_evaluator(const UVRequest& r, const std::vector<Species>& data,
    const std::vector<std::string>& gas, const std::vector<std::vector<std::string>>& groups,
    const std::vector<unsigned>& ids, const std::function<IdealTPResult(double)>& eval, unsigned limit, InverseDomain domain) {
    auto a = inverse({r.volume_m3,r.internal_energy_J,r.minimum_K,r.maximum_K,r.element_moles,r.candidates,r.ionized,r.fixed_species,r.budget,false,r.allow_negligible_traces}, data, gas, groups, ids, eval, limit, domain);
    UVResult out; out.tv_result = std::move(a.probe.result); out.target_internal_energy_J = r.internal_energy_J;
    out.internal_energy_residual_J = a.probe.value-r.internal_energy_J; out.energy_scale_J = a.probe.scale;
    out.temperature_bracket_K = a.bracket; out.uv_iterations = a.iterations; out.warnings.push_back(warning); return out;
}
VSResult solve_mx_vs_with_evaluator(const VSRequest& r, const std::vector<Species>& data,
    const std::vector<std::string>& gas, const std::vector<std::vector<std::string>>& groups,
    const std::vector<unsigned>& ids, const std::function<IdealTPResult(double)>& eval, unsigned limit, InverseDomain domain) {
    auto a = inverse({r.volume_m3,r.entropy_J_per_K,r.minimum_K,r.maximum_K,r.element_moles,r.candidates,r.ionized,r.fixed_species,r.budget,true,r.allow_negligible_traces}, data, gas, groups, ids, eval, limit, domain);
    VSResult out; out.tv_result = std::move(a.probe.result); out.target_entropy_J_per_K = r.entropy_J_per_K;
    out.entropy_residual_J_per_K = a.probe.value-r.entropy_J_per_K; out.entropy_scale_J_per_K = a.probe.scale;
    out.temperature_bracket_K = a.bracket; out.iterations = a.iterations; out.warnings.push_back(warning); return out;
}
}
