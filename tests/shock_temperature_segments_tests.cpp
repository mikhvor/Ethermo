#include "shock_temperature_segments.hpp"
#include "calculation_budget.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ethermo;
namespace {
void require(bool v, const char* message) { if (!v) throw std::runtime_error(message); }
template<class F> void reject(F&& f, const char* message) {
    try { f(); } catch (const std::runtime_error&) { return; }
    throw std::runtime_error(message);
}
Interval interval(double lo, double hi) { return {lo, hi, {}}; }
ElementVector hydrogen() { ElementVector v{}; v[*element_index("H")] = 1; return v; }
std::vector<Species> fixture() {
    return {{"H", {0,1,0,0}, false, {interval(500,1000), interval(900,1200), interval(1300,1500)}, false, 0, "fixture"},
            {"H2", {0,2,0,0}, false, {interval(700,1300)}, false, 0, "fixture"},
            {"H(cr)", {0,1,0,0}, true, {interval(500,900)}, false, 0, "fixture"},
            {"H+", {0,1,0,0}, false, {interval(500,1500)}, false, 0, "fixture", 1},
            {"e-", {}, false, {interval(500,1500)}, false, 0, "fixture", -1},
            {"O2", {0,0,2,0}, false, {interval(500,1500)}, false, 0, "fixture"},
            {"Hsynthetic", {0,1,0,0}, false, {}, true, 0, "fixture"}};
}
std::size_t id(const ShockTemperaturePlan& p, const std::string& n) {
    for (std::size_t i = 0; i < p.species.size(); ++i) if (p.species[i].name == n) return i;
    throw std::runtime_error("Species missing: " + n);
}
bool has(const std::vector<std::size_t>& v, std::size_t n) { return std::find(v.begin(), v.end(), n) != v.end(); }
const ShockTemperatureSegment& segment(const ShockTemperaturePlan& p, double lo, double hi) {
    for (const auto& s : p.segments) if (s.lower_K == lo && s.upper_K == hi) return s;
    throw std::runtime_error("Segment missing");
}
const ShockTemperatureBoundary& boundary(const ShockTemperaturePlan& p, double t) {
    for (const auto& b : p.boundaries) if (b.temperature_K == t) return b;
    throw std::runtime_error("Boundary missing");
}
void synthetic_fixture() {
    auto p = plan_shock_temperature_segments(hydrogen(), false, {}, 500, 1500, fixture());
    require(p.species.size() == 4, "neutral compatibility");
    require(std::is_sorted(p.species.begin(), p.species.end(), [](const auto& a, const auto& b) { return a.name < b.name; }), "species ordering");
    auto h = id(p, "H"), h2 = id(p, "H2"), solid = id(p, "H(cr)"), synthetic = id(p, "Hsynthetic");
    require(p.species[solid].condensed && p.species[synthetic].synthetic, "phase or synthetic marker");
    require(has(segment(p,900,1000).coverage.available, h), "overlap dropped");
    require(has(segment(p,1000,1200).coverage.available, h), "overlap after edge dropped");
    require(has(segment(p,1200,1300).coverage.unavailable, h), "gap hidden");
    require(has(boundary(p,1200).coverage.available, h) && has(boundary(p,1300).coverage.available, h), "gap exact endpoints");
    require(has(boundary(p,900).coverage.available, solid) && has(segment(p,900,1000).coverage.unavailable, solid), "condensed endpoint");
    require(has(segment(p,500,700).coverage.unavailable, h2) && has(boundary(p,700).coverage.available, h2), "molecule endpoint");
    require(has(segment(p,900,1000).coverage.unavailable, synthetic), "synthetic was treated as NASA");
    for (const auto& s : p.segments) {
        require(s.has_interior_point && s.has_search_interval, "normal segment lacks interior");
        require(s.lower_K < s.first_interior_K && s.last_interior_K < s.upper_K, "noninterior endpoints");
        require(s.coverage.available.size() + s.coverage.unavailable.size() == p.species.size(), "incomplete classification");
    }
    auto ions = plan_shock_temperature_segments(hydrogen(), true, {"H2"}, 500, 1500, fixture());
    (void)id(ions,"H+"); (void)id(ions,"e-");
    require(std::none_of(ions.species.begin(), ions.species.end(), [](const auto& s){ return s.name == "H2"; }), "exact exclusion ignored");
}
void representability() {
    double a = 1000, b = std::nextafter(a, std::numeric_limits<double>::infinity());
    double c = std::nextafter(b, std::numeric_limits<double>::infinity());
    double d = std::nextafter(c, std::numeric_limits<double>::infinity());
    std::vector<Species> data{{"H", {0,1,0,0}, false, {interval(500,a), interval(b,c), interval(d,1500)}, false, 0, "fixture"}};
    auto p = plan_shock_temperature_segments(hydrogen(), false, {}, 500, 1500, data);
    const auto& none = segment(p,a,b);
    require(!none.has_interior_point && !none.has_search_interval && none.coverage.available.empty() && none.coverage.unavailable.empty(), "empty binary64 interval");
    (void)boundary(p,a); (void)boundary(p,b);
    data[0].intervals = {interval(500,a), interval(c,1500)};
    p = plan_shock_temperature_segments(hydrogen(), false, {}, 500, 1500, data);
    const auto& one = segment(p,a,c);
    require(one.has_interior_point && !one.has_search_interval && one.first_interior_K == b && one.last_interior_K == b, "single binary64 point");
    require(has(one.coverage.unavailable, id(p,"H")), "single point coverage");
}
void real_nasa() {
    ElementVector element_moles{}; element_moles[*element_index("N")] = 0.8; element_moles[*element_index("O")] = 0.2;
    auto p = plan_shock_temperature_segments(element_moles, true, {}, 1000, 20000, nasa_species());
    const auto& b = boundary(p,6000);
    auto no2 = id(p,"NO2"), o3 = id(p,"O3"), n2 = id(p,"N2"), o2 = id(p,"O2");
    require(has(b.coverage.available,no2) && has(b.coverage.available,o3), "exact 6000 boundary coverage");
    bool high = false;
    for (const auto& s : p.segments) if (s.lower_K <= 8000 && s.upper_K >= 16000) {
        require(has(s.coverage.available,n2) && has(s.coverage.available,o2), "N2/O2 high-temperature coverage");
        require(has(s.coverage.unavailable,no2) && has(s.coverage.unavailable,o3), "missing high-temperature species hidden");
        high = true;
    }
    require(high, "high-temperature segment missing");
}
void validation() {
    auto f = fixture(); auto e = hydrogen();
    reject([&]{ plan_shock_temperature_segments(e,false,{"H2","H2"},500,1500,f); }, "duplicate exclusion accepted");
    reject([&]{ plan_shock_temperature_segments(e,false,{"h2"},500,1500,f); }, "unknown exclusion accepted");
    auto duplicate = f; duplicate.push_back(f[0]);
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,duplicate); }, "duplicate catalog accepted");
    auto bad = f; bad[0].intervals[0].maximum_K = 499;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,bad); }, "bad interval accepted");
    bad = f; bad[0].atoms[1] = -1;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,bad); }, "bad atoms accepted");
    bad = f; bad[4].charge = 0;
    reject([&]{ plan_shock_temperature_segments(e,true,{},500,1500,bad); }, "bad electron accepted");
    e[1] = std::numeric_limits<double>::quiet_NaN();
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f); }, "bad balance accepted");
    e = hydrogen(); ShockTemperatureLimits limits; limits.max_segments = 1;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "segment limit ignored");
    limits = {}; limits.max_estimated_bytes = 128;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "memory limit ignored");
    limits = {}; limits.max_references = 2;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "reference limit ignored");
    limits = {}; limits.max_intervals_per_species = 1;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "interval limit ignored");
    limits = {}; limits.max_species = 1;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "species limit ignored");
    limits = {}; limits.max_catalog_species = 1;
    reject([&]{ plan_shock_temperature_segments(e,false,{},500,1500,f,limits); }, "catalog limit ignored");
    CalculationBudget stop; stop.cancel(); bool cancelled = false;
    try { (void)plan_shock_temperature_segments(e,false,{},500,1500,f,{},&stop); }
    catch (const CalculationCancelled&) { cancelled = true; }
    require(cancelled, "cancellation lost");
    const auto now = CalculationBudget::Clock::now(); int calls = 0;
    CalculationBudget deadline(now + std::chrono::seconds(1), [&] {
        return ++calls < 20 ? now : now + std::chrono::seconds(2);
    });
    cancelled = false;
    try { (void)plan_shock_temperature_segments(e,false,{},500,1500,f,{},&deadline); }
    catch (const CalculationCancelled& c) { cancelled = c.reason() == CalculationCancelled::Reason::deadline; }
    require(cancelled && calls >= 20, "cooperative deadline lost");
}
} // namespace
int main() {
    try { synthetic_fixture(); representability(); real_nasa(); validation(); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
    std::cout << "shock temperature segment tests passed\n";
}
