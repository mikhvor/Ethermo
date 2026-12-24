#include "shock_temperature_segments.hpp"
#include "calculation_budget.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
void checkpoint(const CalculationBudget* budget) { if (budget) budget->checkpoint(); }

struct Ledger {
    const ShockTemperatureLimits& limits;
    std::size_t references{}, bytes{};
    void add(std::size_t refs, std::size_t amount) {
        if (refs > limits.max_references - references || amount > limits.max_estimated_bytes - bytes)
            throw std::runtime_error("Shock temperature planner structural budget exceeded");
        references += refs; bytes += amount;
    }
    template<class T> void node() { add(1, 2 * (sizeof(T) + 4 * sizeof(void*))); }
    void string(const std::string& value) {
        if (value.size() > limits.max_estimated_bytes / 2)
            throw std::runtime_error("Shock temperature planner metadata budget exceeded");
        add(0, 2 * value.size());
    }
};

bool covers(const ShockTemperatureSpecies& s, double lo, double hi,
            const CalculationBudget* budget) {
    if (s.synthetic) return false;
    for (const auto& range : s.intervals_K) {
        checkpoint(budget);
        // All internal endpoints split the plan, so a single NASA interval
        // must cover the entire segment (or exact boundary point).
        if (range[0] <= lo && range[1] >= hi) return true;
    }
    return false;
}

ShockTemperatureCoverage classify(const std::vector<ShockTemperatureSpecies>& species,
                                   double lo, double hi, Ledger& ledger,
                                   const CalculationBudget* budget) {
    ShockTemperatureCoverage out;
    for (std::size_t i = 0; i < species.size(); ++i) {
        checkpoint(budget);
        ledger.add(1, 2 * sizeof(std::size_t));
        (covers(species[i], lo, hi, budget) ? out.available : out.unavailable).push_back(i);
    }
    return out;
}
} // namespace

ShockTemperaturePlan plan_shock_temperature_segments(
    const ElementVector& element_moles, bool ionized, const std::vector<std::string>& excluded_species,
    double minimum_K, double maximum_K, const std::vector<Species>& catalog,
    const ShockTemperatureLimits& limits, const CalculationBudget* budget) {
    checkpoint(budget);
    if (!std::isfinite(minimum_K) || !std::isfinite(maximum_K) || minimum_K <= 0 || maximum_K <= minimum_K)
        throw std::runtime_error("Invalid shock temperature range");
    if (!limits.max_catalog_species || !limits.max_species || !limits.max_intervals_per_species ||
        !limits.max_segments || !limits.max_references || !limits.max_estimated_bytes)
        throw std::runtime_error("Invalid shock temperature planner limits");
    if (catalog.size() > limits.max_catalog_species)
        throw std::runtime_error("Shock temperature catalog limit exceeded");
    bool any_element = false;
    for (const auto value : element_moles) {
        if (!std::isfinite(value) || value < 0)
            throw std::runtime_error("Invalid shock element inventory");
        any_element |= value > 0;
    }
    if (!any_element) throw std::runtime_error("Empty shock element inventory");

    Ledger ledger{limits};
    std::map<std::string, const Species*> by_name;
    for (const auto& s : catalog) {
        checkpoint(budget);
        ledger.node<std::pair<const std::string, const Species*>>(); ledger.string(s.name);
        if (s.name.empty() || !by_name.emplace(s.name, &s).second)
            throw std::runtime_error("Empty or duplicate shock catalog name");
    }
    std::set<std::string> excluded;
    for (const auto& name : excluded_species) {
        checkpoint(budget); ledger.node<std::string>(); ledger.string(name);
        if (!by_name.count(name) || !excluded.insert(name).second)
            throw std::runtime_error("Unknown or duplicate shock exclusion: " + name);
    }

    ShockTemperaturePlan out{minimum_K, maximum_K, {}, {}, {}};
    std::set<double> edges;
    ledger.node<double>(); ledger.node<double>();
    edges.insert(minimum_K); edges.insert(maximum_K);
    // The map gives stable exact-name ordering independent of catalog order.
    for (const auto& entry : by_name) {
        checkpoint(budget);
        const auto& s = *entry.second;
        if (excluded.count(s.name)) continue;
        bool has_atoms = false, compatible = true;
        for (std::size_t i = 0; i < element_count; ++i) {
            const double n = s.atoms[i];
            if (!std::isfinite(n) || n < 0) throw std::runtime_error("Invalid shock species composition: " + s.name);
            has_atoms |= n > 0;
            if (n > 0 && element_moles[i] == 0) compatible = false;
        }
        const bool electron = s.name == "e-" && s.charge == -1 && !s.condensed && !has_atoms;
        if ((!has_atoms && !electron) || (s.name == "e-" && !electron))
            throw std::runtime_error("Invalid shock species composition: " + s.name);
        if (!compatible || (!ionized && s.charge != 0)) continue;
        if (s.intervals.size() > limits.max_intervals_per_species)
            throw std::runtime_error("Shock species interval limit exceeded: " + s.name);
        if (out.species.size() >= limits.max_species)
            throw std::runtime_error("Shock species limit exceeded");
        ledger.add(1, 2 * sizeof(ShockTemperatureSpecies)); ledger.string(s.name);
        ShockTemperatureSpecies item{s.name, s.condensed, s.charge, s.synthetic, {}};
        for(std::size_t e=0;e<element_count;++e)if(s.atoms[e]>0)item.elements.set(e);
        for (const auto& r : s.intervals) {
            checkpoint(budget);
            if (!std::isfinite(r.minimum_K) || !std::isfinite(r.maximum_K) ||
                r.minimum_K <= 0 || r.maximum_K <= r.minimum_K)
                throw std::runtime_error("Invalid shock NASA interval: " + s.name);
            ledger.add(1, 2 * sizeof(std::array<double, 2>));
            item.intervals_K.push_back({r.minimum_K, r.maximum_K});
            if (!s.synthetic) for (double t : {r.minimum_K, r.maximum_K}) {
                if (t > minimum_K && t < maximum_K && !edges.count(t)) {
                    ledger.node<double>(); edges.insert(t);
                    if (edges.size() - 1 > limits.max_segments)
                        throw std::runtime_error("Shock temperature segment limit exceeded");
                }
            }
        }
        std::sort(item.intervals_K.begin(), item.intervals_K.end());
        out.species.push_back(std::move(item));
    }
    for (double t : edges) {
        checkpoint(budget); ledger.add(1, 2 * sizeof(ShockTemperatureBoundary));
        out.boundaries.push_back({t, classify(out.species, t, t, ledger, budget)});
    }
    for (auto a = edges.begin(), b = std::next(a); b != edges.end(); ++a, ++b) {
        checkpoint(budget); ledger.add(1, 2 * sizeof(ShockTemperatureSegment));
        ShockTemperatureSegment segment{};
        segment.lower_K = *a; segment.upper_K = *b;
        segment.first_interior_K = std::nextafter(*a, *b);
        segment.last_interior_K = std::nextafter(*b, *a);
        segment.has_interior_point = segment.first_interior_K <= segment.last_interior_K;
        segment.has_search_interval = segment.first_interior_K < segment.last_interior_K;
        if (segment.has_interior_point)
            segment.coverage = classify(out.species, segment.first_interior_K, segment.last_interior_K, ledger, budget);
        out.segments.push_back(std::move(segment));
    }
    checkpoint(budget);
    return out;
}
} // namespace ethermo
