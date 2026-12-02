#include "phase_grid.hpp"
#include <cmath>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
std::vector<double> axis(double start, double end, unsigned count, bool fraction) {
    if (!std::isfinite(start) || !std::isfinite(end) || count == 0 || count > 64 ||
        (count == 1 ? start != end : start >= end) || !std::isfinite(end - start) ||
        (fraction ? (start < 0 || end > 1) : (start <= 0 || end <= 0)))
        throw std::runtime_error("Invalid grid axis or count");
    std::vector<double> out; out.reserve(count);
    for (unsigned i = 0; i < count; ++i) {
        double v = i == 0 || count == 1 ? start : i + 1 == count ? end :
            start + (end - start) * (static_cast<double>(i) / (count - 1));
        if (!std::isfinite(v) || (!out.empty() && v <= out.back()))
            throw std::runtime_error("Grid coordinates cannot be represented distinctly");
        out.push_back(v);
    }
    return out;
}
void component(const std::array<double,4>& b) {
    bool positive = false;
    for (double v : b) {
        if (!std::isfinite(v) || v < 0) throw std::runtime_error("Invalid grid component");
        positive |= v > 0;
    }
    if (!positive) throw std::runtime_error("Empty grid component");
}
}
ThermodynamicDataProvenance thermodynamic_data_provenance(const std::vector<Species>& data) {
    if (&data == &nasa_species()) {
        return {"NASA9_pinned", "2f79a647e85737742fb08a127da00d1ea1d069da",
            "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363", standard_pressure};
    }
    return {"caller_supplied", std::nullopt, std::nullopt, standard_pressure};
}
GridResult calculate_binary_grid(const GridRequest& r, const std::vector<Species>& data) {
    if (r.x_count == 0 || r.t_count == 0 || r.x_count > 64 || r.t_count > 64 ||
        r.t_count > 1024 / r.x_count) throw std::runtime_error("Invalid grid dimensions");
    auto t = axis(r.t_start_K, r.t_end_K, r.t_count, false);
    auto x = axis(r.x_start, r.x_end, r.x_count, true);
    component(r.component_a_atom_mol); component(r.component_b_atom_mol);
    if (!std::isfinite(r.pressure_Pa) || r.pressure_Pa <= 0 ||
        !std::isfinite(r.phase_threshold_mol) || r.phase_threshold_mol < 0)
        throw std::runtime_error("Invalid grid pressure or threshold");
    if (r.candidates.empty()) throw std::runtime_error("Provide candidate species");
    std::set<std::string> names;
    for (const auto& name : r.candidates) {
        if (!names.insert(name).second) throw std::runtime_error("Duplicate candidate: " + name);
        (void)find_species(data, name);
    }
    GridResult out; out.request = r; out.temperature_axis_K = std::move(t); out.x_axis = std::move(x);
    out.thermodynamic_data = thermodynamic_data_provenance(data);
    out.points.reserve(static_cast<size_t>(r.t_count) * r.x_count);
    unsigned successes = 0;
    for (unsigned ti = 0; ti < r.t_count; ++ti) {
        BinaryMapRequest row{r.component_a_atom_mol, r.component_b_atom_mol, out.temperature_axis_K[ti],
            r.pressure_Pa, r.candidates, r.x_start, r.x_end, r.x_count, r.phase_threshold_mol};
        auto calculated = calculate_binary_map(row, data);
        for (unsigned xi = 0; xi < r.x_count; ++xi) {
            auto point = std::move(calculated.points[xi]);
            successes += point.tp_result.has_value() ? 1u : 0u;
            const unsigned index = ti * r.x_count + xi;
            point.index = index;
            out.points.push_back({index, ti, xi, out.temperature_axis_K[ti], out.x_axis[xi], std::move(point)});
        }
    }
    out.status = successes == out.points.size() ? "complete" : successes ? "partial" : "failed";
    return out;
}
}
