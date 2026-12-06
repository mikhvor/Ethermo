#include "thermo.hpp"
#include "dos_parser.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {

void coordinates(double start, double end, unsigned count, bool fraction) {
    if (!std::isfinite(start) || !std::isfinite(end) || count == 0 || count > 256 ||
        (count == 1 ? start != end : start >= end) || !std::isfinite(end - start))
        throw std::runtime_error("Invalid analysis range or count");
    if (fraction ? (start < 0 || end > 1) : (start <= 0 || end <= 0))
        throw std::runtime_error("Analysis coordinates outside permitted range");
}
void balance(const ElementVector& values) {
    bool nonzero = false;
    for (double v : values) {
        if (!std::isfinite(v) || v < 0) throw std::runtime_error("Invalid element balance");
        nonzero |= v > 0;
    }
    if (!nonzero) throw std::runtime_error("Empty element balance");
}
void fixed_balance(const ElementVector& values) {
    balance(values);
    for (double v : values)
        if (v > 0 && v < 1e-12) throw std::runtime_error("Positive element amounts must be >= 1e-12 mol");
}
void candidates(const std::vector<std::string>& names, const std::vector<Species>& data) {
    std::set<std::string> seen;
    for (const auto& name : names) {
        if (!seen.insert(name).second) throw std::runtime_error("Duplicate candidate: " + name);
        (void)find_species(data, name);
    }
}
double coordinate(double start, double end, unsigned count, unsigned i) {
    return count == 1 || i == 0 ? start : i + 1 == count ? end :
        start + (end - start) * (static_cast<double>(i) / (count - 1));
}
void finish(AnalysisResult& output, unsigned successes) {
    output.status = successes == output.points.size() ? "complete" : successes ? "partial" : "failed";
}
bool excluded(const Species& s, const ElementVector& b) {
    for (size_t i = 0; i < b.size(); ++i) if (s.atoms[i] > 0 && b[i] == 0) return true;
    return false;
}
} // namespace

AnalysisResult calculate_series(const SeriesRequest& r, const std::vector<Species>& data) {
    coordinates(r.start, r.end, r.count, false);
    const bool hp = r.axis == SeriesAxis::hp_pressure;
    if (!hp && r.axis != SeriesAxis::tp_pressure && r.axis != SeriesAxis::tp_temperature)
        throw std::runtime_error("Invalid series axis");
    if (hp) {
        fixed_balance(r.hp.element_moles); candidates(r.hp.candidates, data);
        if (!std::isfinite(r.hp.enthalpy_J) || !std::isfinite(r.hp.minimum_K) ||
            !std::isfinite(r.hp.maximum_K) || r.hp.minimum_K <= 0 || r.hp.maximum_K <= r.hp.minimum_K)
            throw std::runtime_error("Invalid HP series input");
        if (r.hp.enthalpy_provenance != "user_direct" && r.hp.enthalpy_provenance != "user_table_unverified")
            throw std::runtime_error("Invalid HP enthalpy provenance");
        for (const auto& w : r.hp.warnings) if (w.empty()) throw std::runtime_error("Empty HP warning");
    } else {
        fixed_balance(r.tp.element_moles); candidates(r.tp.candidates, data);
        const double fixed = r.axis == SeriesAxis::tp_temperature ? r.tp.pressure_Pa : r.tp.temperature_K;
        if (!std::isfinite(fixed) || fixed <= 0) throw std::runtime_error("Invalid fixed series parameter");
    }
    AnalysisResult output; output.points.reserve(r.count); unsigned successes = 0;
    for (unsigned i = 0; i < r.count; ++i) {
        AnalysisPoint point; point.index = i; point.axis_value = coordinate(r.start, r.end, r.count, i);
        point.element_moles = hp ? r.hp.element_moles : r.tp.element_moles;
        try {
            if (hp) { auto q = r.hp; q.pressure_Pa = point.axis_value; if(q.candidates.empty()) q.candidates=automatic_candidates(q.element_moles,q.minimum_K,q.maximum_K,false,data); point.candidates=q.candidates; point.hp_result = solve_hp(q, data); }
            else { auto q = r.tp; if (r.axis == SeriesAxis::tp_temperature) q.temperature_K = point.axis_value;
                   else q.pressure_Pa = point.axis_value; if(q.candidates.empty()) q.candidates=automatic_candidates(q.element_moles,q.temperature_K,q.temperature_K,false,data); point.candidates=q.candidates; point.tp_result = solve(q, data); }
            ++successes;
        } catch (const std::runtime_error& e) { point.error = e.what(); }
        output.points.push_back(std::move(point));
    }
    finish(output, successes); return output;
}

AnalysisResult calculate_binary_map(const BinaryMapRequest& r, const std::vector<Species>& data) {
    coordinates(r.start, r.end, r.count, true);
    balance(r.component_a_atom_mol); balance(r.component_b_atom_mol); candidates(r.candidates, data);
    if (!std::isfinite(r.temperature_K) || r.temperature_K <= 0 || !std::isfinite(r.pressure_Pa) ||
        r.pressure_Pa <= 0 || !std::isfinite(r.phase_threshold_mol) || r.phase_threshold_mol < 0)
        throw std::runtime_error("Invalid phase map parameter");
    AnalysisResult output; output.points.reserve(r.count); unsigned successes = 0;
    for (unsigned i = 0; i < r.count; ++i) {
        AnalysisPoint point; point.index = i; point.axis_value = coordinate(r.start, r.end, r.count, i);
        for (size_t e = 0; e < element_count; ++e) {
            point.element_moles[e] = (1 - point.axis_value) * r.component_a_atom_mol[e] +
                                      point.axis_value * r.component_b_atom_mol[e];
            if (!std::isfinite(point.element_moles[e])) throw std::runtime_error("Phase map balance overflow");
        }
        try {
            Request q{r.temperature_K, r.pressure_Pa, point.element_moles, r.candidates};
            if(q.candidates.empty()) q.candidates=automatic_candidates(q.element_moles,q.temperature_K,q.temperature_K,false,data);
            point.candidates=q.candidates;
            point.tp_result = solve(q, data);
            for (const auto& a : point.tp_result->amounts) if (!a.condensed) {
                point.gas_total_mol += a.moles; point.gas_species.push_back(a);
            }
            if (!std::isfinite(point.gas_total_mol)) throw std::runtime_error("Gas amount overflow");
            for (const auto& name : q.candidates) {
                const auto& s = find_species(data, name);
                if (!s.condensed) continue;
                if (excluded(s, point.element_moles)) { point.phases.push_back({name, 0, "excluded_zero_balance"}); continue; }
                auto it = std::find_if(point.tp_result->amounts.begin(), point.tp_result->amounts.end(),
                                       [&](const Amount& a) { return a.name == name && a.condensed; });
                if (it == point.tp_result->amounts.end()) throw std::runtime_error("Missing selected condensed phase: " + name);
                point.phases.push_back({name, it->moles, it->moles > r.phase_threshold_mol ? "present" : "below_threshold"});
            }
            ++successes;
        } catch (const std::runtime_error& e) {
            point.tp_result.reset(); point.gas_species.clear(); point.phases.clear(); point.gas_total_mol = 0;
            point.error = e.what();
        }
        output.points.push_back(std::move(point));
    }
    finish(output, successes); return output;
}
} // namespace ethermo
