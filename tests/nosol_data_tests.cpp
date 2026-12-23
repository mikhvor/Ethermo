#include "nosol_data.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace ethermo;
namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
bool close(double a, double b) { return std::abs(a-b) <= 1e-9 * std::max({1.0, std::abs(a), std::abs(b)}); }
ElementVector carbon() { ElementVector e{}; e[0] = 1; return e; }
Species phase(const std::string& n) {
    Interval r{500, 3000, {}}; r.coefficients[2] = 3.5; r.coefficients[3] = 0.0001; r.coefficients[7] = 123; r.coefficients[8] = 4;
    return {n, carbon(), true, {r}, false, 0, "original", 0};
}
void expect(NoSolDataErrorKind kind, const ElementVector& atoms, double t, const std::vector<Species>& s,
            NoSolCoverage coverage = NoSolCoverage::require_minimum) {
    try { (void)make_nosol_data(atoms, t, s, {}, nullptr, coverage); }
    catch (const NoSolDataError& error) { require(error.kind == kind, "wrong error kind"); return; }
    throw std::runtime_error("expected failure");
}
void synthetic_tests() {
    auto gas = phase("C"); gas.condensed = false;
    auto liquid = phase("C(L)");
    const std::vector<Species> source{gas, phase("C(gr)"), phase("C(cr)"), liquid};
    const auto out = make_nosol_data(carbon(), 200, source);
    require(out.species.size() == 2 && out.mappings.size() == 2 && out.extrapolations.size() == 1, "mapping or output count");
    require(source[3].intervals.size() == 1 && source[3].reference == "original", "source modified");
    require(out.species[0].name == gas.name && out.species[0].reference == gas.reference, "gas changed");
    const auto& extended = out.species[1];
    require(extended.intervals.size() == 2 && out.extrapolations[0].original_minimum_K == 500, "missing extension metadata");
    require(extended.intervals[0].origin==IntervalOrigin::nosol_constant_cp_extension && extended.intervals[1].origin==IntervalOrigin::source, "interval provenance");
    const auto original = nasa_properties(liquid, 500);
    const auto below = nasa_properties(extended, std::nextafter(500.0, 0.0));
    require(close(original.cp_J_mol_K, below.cp_J_mol_K) && close(original.h_J_mol, below.h_J_mol) &&
            close(original.s_J_mol_K, below.s_J_mol_K) && close(original.g_rt, below.g_rt), "edge continuity");
    require(std::isfinite(nasa_properties(extended, 200).g_rt), "minimum boundary");
    require(std::isfinite(nasa_properties(extended, 3000).g_rt), "maximum boundary");
    expect(NoSolDataErrorKind::missing_liquid, carbon(), 200, {phase("C(gr)")});
    expect(NoSolDataErrorKind::missing_liquid, carbon(), 200, {phase("C(gr)"), phase("isomer(L)")});
    expect(NoSolDataErrorKind::ambiguous_liquid, carbon(), 200, {phase("C(gr)"), liquid, phase("C(l)")});
    expect(NoSolDataErrorKind::malformed_catalog, carbon(), 200, {liquid, liquid});
    auto charged = liquid; charged.charge = 1;
    expect(NoSolDataErrorKind::malformed_catalog, carbon(), 200, {charged});
    auto mismatch = liquid; mismatch.atoms[0] = 2;
    expect(NoSolDataErrorKind::malformed_catalog, carbon(), 200, {phase("C(gr)"), mismatch});
    auto gap = liquid; gap.intervals.push_back(gap.intervals.front()); gap.intervals[1].minimum_K = 3001; gap.intervals[1].maximum_K = 4000;
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 200, {gap});
    gap.intervals[1].minimum_K = 2999;
    expect(NoSolDataErrorKind::malformed_catalog, carbon(), 200, {gap});
    auto discontinuous = liquid; discontinuous.intervals.push_back(discontinuous.intervals.front());
    discontinuous.intervals[1].minimum_K = 3000; discontinuous.intervals[1].maximum_K = 4000;
    discontinuous.intervals[1].coefficients[7] += 100;
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 200, {discontinuous});
    discontinuous.intervals[1].coefficients[7] -= 100;
    discontinuous.intervals[1].coefficients[8] += 1;
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 200, {discontinuous});
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 3001, {liquid});
    auto hot_gas = gas; hot_gas.intervals[0].maximum_K = 4000;
    const auto direct = NoSolCoverage::direct_points;
    const auto hot = make_nosol_data(carbon(), 3001, {hot_gas, phase("C(gr)"), liquid}, {}, nullptr, direct);
    require(hot.species.size() == 2 && hot.mappings.size() == 1 && hot.extrapolations.empty() &&
            hot.species.back().intervals.back().maximum_K == 3000, "direct job changed liquid coverage");
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 4001, {discontinuous}, direct);
    expect(NoSolDataErrorKind::missing_liquid, carbon(), 3001, {hot_gas, phase("C(gr)")}, direct);
    expect(NoSolDataErrorKind::invalid_input, carbon(), 0, source);
    expect(NoSolDataErrorKind::invalid_input, carbon(), std::numeric_limits<double>::infinity(), source);
    expect(NoSolDataErrorKind::incomplete_coverage, carbon(), 200, {});
    auto badcp = liquid; badcp.intervals[0].coefficients = {}; badcp.intervals[0].coefficients[2] = -1;
    expect(NoSolDataErrorKind::numerical_failure, carbon(), 200, {badcp});
    expect(NoSolDataErrorKind::numerical_failure, carbon(), 3001, {hot_gas, badcp}, direct);
    auto overflow = liquid; overflow.intervals[0].coefficients[2] = std::numeric_limits<double>::max();
    expect(NoSolDataErrorKind::numerical_failure, carbon(), 200, {overflow});
    auto unavailable = phase("X(cr)"); unavailable.atoms[1] = 1;
    require(make_nosol_data(carbon(), 200, {gas, unavailable}).species.size() == 1, "incompatible species included");
    const auto unmodified = make_nosol_data(carbon(), 500, {liquid});
    require(unmodified.extrapolations.empty() && unmodified.species[0].reference == liquid.reference, "unmodified liquid changed");
}
void nasa_tests() {
    const auto& source = nasa_species();
    ElementVector argon{}; argon[*element_index("Ar")] = 1;
    const auto full = make_nosol_data(argon, 300, source);
    require(find_species(full.species, "e-").charge == -1, "NASA electron absent");
    require(find_species(full.species, "Ar+").charge == 1, "NASA positive ion absent");
    require(find_species(full.species, "e-").charge != 0, "electron must remain charged for downstream Noion filtering");
    expect(NoSolDataErrorKind::missing_liquid, carbon(), 300, source);
    auto bad_electron = find_species(source, "e-");
    bad_electron.charge = 0;
    expect(NoSolDataErrorKind::malformed_catalog, argon, 300, {bad_electron});
    bad_electron.charge = -1; bad_electron.condensed = true;
    expect(NoSolDataErrorKind::malformed_catalog, argon, 300, {bad_electron});
    bad_electron.condensed = false; bad_electron.atoms[0] = 1;
    expect(NoSolDataErrorKind::malformed_catalog, argon, 300, {bad_electron});
    bad_electron.atoms = {}; bad_electron.name = "ghost";
    expect(NoSolDataErrorKind::malformed_catalog, argon, 300, {bad_electron});
    for (const auto& pair : {std::pair<const char*, const char*>{"Al2O3(a)", "Al2O3(L)"}, {"K(cr)", "K(L)"}, {"Na(cr)", "Na(L)"}}) {
        const auto solid = find_species(source, pair.first), liquid = find_species(source, pair.second);
        const auto out = make_nosol_data(solid.atoms, 200, {solid, liquid});
        require(out.mappings.size() == 1 && out.extrapolations.size() == 1, "NASA mapping");
        require(out.species[0].intervals[0].origin==IntervalOrigin::nosol_constant_cp_extension &&
                out.species[0].intervals[1].origin==IntervalOrigin::source, "NASA extension marker");
        const double edge = liquid.intervals[0].minimum_K;
        const auto original = nasa_properties(liquid, edge);
        const auto below = nasa_properties(out.species[0], std::nextafter(edge, 0.0));
        require(close(original.cp_J_mol_K, below.cp_J_mol_K) && close(original.h_J_mol, below.h_J_mol) &&
                close(original.s_J_mol_K, below.s_J_mol_K) && close(original.g_rt, below.g_rt), "NASA continuity");
    }
}
void carbon_model_tests() {
    const auto& original=nasa_species();
    const auto count=original.size();
    NoSolCarbonOptions options;options.enable_builtin_carbon_liquid=true;options.maximum_K=6000;
    const auto transformed=make_nosol_data(carbon(),200,original,options);
    require(transformed.carbon_model.has_value(),"carbon provenance missing");
    const auto& info=*transformed.carbon_model;
    require(info.anchor_K==5000 && info.minimum_K==200 && info.maximum_K==6000 && info.license=="CC BY 4.0","carbon provenance invalid");
    const auto& liquid=find_species(transformed.species,"C(L)");
    require(liquid.intervals[0].origin==IntervalOrigin::nosol_constant_cp_extension &&
            liquid.intervals[1].origin==IntervalOrigin::source,"carbon extension marker");
    require(std::any_of(transformed.mappings.begin(),transformed.mappings.end(),[](const NoSolPhaseMapping& m){return m.solid_name=="C(gr)" && m.liquid_name=="C(L)";}),"carbon mapping missing");
    // Independent finite differences of the published two-state G equation.
    const auto g=[](double t){const double r=8.31451,theta=1400.;const double d=59147.-49.61*t+2.9806*t*std::log(t);
        return 1.5*r*theta+3*r*t*std::log(-std::expm1(-theta/t))+63887.-8.2*t-0.0004185*t*t-r*t*std::log1p(std::exp(-d/(r*t)));};
    const double t=5000,step=.1,gm=g(t-step),g0=g(t),gp=g(t+step);
    const double entropy=-(gp-gm)/(2*step), enthalpy=g0+t*entropy;
    const double cp=-t*(gp-2*g0+gm)/(step*step);
    const auto anchor=nasa_properties(liquid,t);
    require(std::abs(anchor.h_J_mol-enthalpy)<.01 && std::abs(anchor.s_J_mol_K-entropy)<1e-5 && std::abs(anchor.cp_J_mol_K-cp)<.01,"carbon anchor differs from independent derivative");
    require(std::abs(anchor.g_rt*gas_constant*t-g0)<1e-6,"carbon Gibbs anchor");
    for (double value:{200.,2000.,5000.,6000.}) {
        const auto p=nasa_properties(liquid,value);
        require(p.cp_J_mol_K>0 && close(p.cp_J_mol_K,anchor.cp_J_mol_K),"carbon Cp continuation");
        require(close(p.h_J_mol,anchor.h_J_mol+anchor.cp_J_mol_K*(value-t)),"carbon H continuation");
        require(close(p.s_J_mol_K,anchor.s_J_mol_K+anchor.cp_J_mol_K*std::log(value/t)),"carbon S continuation");
    }
    require(original.size()==count && std::none_of(original.begin(),original.end(),[](const Species& s){return s.name=="C(L)";}),"builtin catalog changed");
    auto copy=original;
    try {(void)make_nosol_data(carbon(),200,copy,options);throw std::runtime_error("copied catalog accepted");}
    catch(const NoSolDataError& e){require(e.kind==NoSolDataErrorKind::invalid_input,"copied catalog wrong error");}
    for (const auto range:{std::pair<double,double>{199,6000}, {200,6001}, {200,0}}) {
        options.maximum_K=range.second;
        try {(void)make_nosol_data(carbon(),range.first,original,options);throw std::runtime_error("out-of-domain carbon accepted");}
        catch(const NoSolDataError& e){require(e.kind==NoSolDataErrorKind::incomplete_coverage,"domain wrong error");}
    }
}
}
int main() {
    try { synthetic_tests(); nasa_tests(); carbon_model_tests(); std::cout << "NoSol data prototype tests passed\n"; return 0; }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
