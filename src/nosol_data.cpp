#include "calculation_budget.hpp"
#include "nosol_data.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace ethermo {
NoSolDataError::NoSolDataError(NoSolDataErrorKind k, const std::string& message)
    : std::runtime_error(message), kind(k) {}

namespace {
[[noreturn]] void fail(NoSolDataErrorKind kind, const std::string& text) {
    throw NoSolDataError(kind, text);
}
struct Phase { std::string base; bool liquid; };
Phase phase_of(const Species& s) {
    const auto pos = s.name.rfind('(');
    if (pos == std::string::npos || pos == 0 || s.name.back() != ')' || pos + 2 >= s.name.size())
        fail(NoSolDataErrorKind::malformed_catalog, "Missing or malformed phase suffix: " + s.name);
    const auto suffix = s.name.substr(pos + 1, s.name.size() - pos - 2);
    if (suffix.find_first_of("() ") != std::string::npos)
        fail(NoSolDataErrorKind::malformed_catalog, "Malformed phase suffix: " + s.name);
    return {s.name.substr(0, pos), suffix == "L" || suffix == "l"};
}
bool finite_properties(const Properties& p) {
    return std::isfinite(p.cp_J_mol_K) && std::isfinite(p.h_J_mol) &&
           std::isfinite(p.s_J_mol_K) && std::isfinite(p.g_rt) && p.cp_J_mol_K > 0;
}
bool close(double a, double b) {
    return std::abs(a - b) <= 1e-10 * std::max({1.0, std::abs(a), std::abs(b)});
}
void validate_liquid(const Species& s) {
    if (s.synthetic || s.intervals.empty())
        fail(NoSolDataErrorKind::incomplete_coverage, "Liquid has no NASA9 data: " + s.name);
    for (std::size_t i = 0; i < s.intervals.size(); ++i) {
        const auto& r = s.intervals[i];
        if (!std::isfinite(r.minimum_K) || !std::isfinite(r.maximum_K) || r.minimum_K <= 0 || r.maximum_K <= r.minimum_K)
            fail(NoSolDataErrorKind::malformed_catalog, "Invalid interval: " + s.name);
        if (!std::all_of(r.coefficients.begin(), r.coefficients.end(), [](double a) { return std::isfinite(a); }))
            fail(NoSolDataErrorKind::malformed_catalog, "Invalid NASA9 coefficients: " + s.name);
        if (i && r.minimum_K < s.intervals[i - 1].maximum_K)
            fail(NoSolDataErrorKind::malformed_catalog, "Overlapping or unsorted intervals: " + s.name);
        if (i && r.minimum_K > s.intervals[i - 1].maximum_K)
            fail(NoSolDataErrorKind::incomplete_coverage, "Gap in liquid data: " + s.name);
    }
}
Properties checked_properties(const Species& s, double t) {
    try {
        const auto p = nasa_properties(s, t);
        if (!finite_properties(p)) fail(NoSolDataErrorKind::numerical_failure, "Invalid heat capacity or properties: " + s.name);
        return p;
    } catch (const NoSolDataError&) { throw; }
      catch (const std::exception& e) { fail(NoSolDataErrorKind::numerical_failure, "Invalid thermodynamic properties for " + s.name + ": " + e.what()); }
}

// Hallstedt SGTE 21He, two-state liquid carbon at 1 bar. The 5000 K
// anchor is an empirical choice informed by ASTRA observations, not a
// universal melting point. R here is the source-model value in J/(mol K).
std::pair<Species, NoSolCarbonModel> carbon_liquid() {
    constexpr double t=5000.0, theta=1400.0, r=8.31451;
    const double x=theta/t, ex=std::exp(x), em1=std::expm1(x);
    const double log_ein=std::log(-std::expm1(-x));
    const double z=-(59147.0-49.61*t+2.9806*t*std::log(t))/(r*t);
    const double zp=59147.0/(r*t*t)-2.9806/(r*t);
    const double zpp=-2.0*59147.0/(r*t*t*t)+2.9806/(r*t*t);
    const double logistic=1.0/(1.0+std::exp(-z));
    const double f=std::log1p(std::exp(z));
    const double g=1.5*r*theta+3*r*t*log_ein+63887.0-8.2*t-0.0004185*t*t-r*t*f;
    const double gp=3*r*(log_ein-x/em1)-8.2-0.000837*t-r*(f+t*logistic*zp);
    const double gpp=-3*r*x*x*ex/(t*em1*em1)-0.000837
        -r*(2*logistic*zp+t*(logistic*zpp+logistic*(1-logistic)*zp*zp));
    const double h=g-t*gp, s=-gp, cp=-t*gpp;
    if (!std::isfinite(g) || !std::isfinite(h) || !std::isfinite(s) || !std::isfinite(cp) || cp<=0)
        fail(NoSolDataErrorKind::numerical_failure, "Invalid SGTE carbon liquid anchor");
    Interval interval{t,nosol_carbon_maximum_K,{}};
    interval.coefficients[2]=cp/gas_constant;
    interval.coefficients[7]=h/gas_constant-interval.coefficients[2]*t;
    interval.coefficients[8]=s/gas_constant-interval.coefficients[2]*std::log(t);
    ElementVector atoms{}; atoms[*element_index("C")]=1;
    Species liquid{"C(L)",atoms,true,{interval},false,0,
        "Hallstedt SGTE 21He: experimental constant Cp from 5000 K; CC BY 4.0",0};
    NoSolCarbonModel info{"Hallstedt SGTE binary collection, He et al. 2021: AlC-21He-3g.tdb",
        "d59c8ca38ae9ee7e75726152d92e71935fc0c5d6aad8a1f4600a2374b490ae0e",
        "CC BY 4.0",t,nosol_carbon_minimum_K,nosol_carbon_maximum_K,h,s,cp};
    return {std::move(liquid),std::move(info)};
}
}

bool is_nosol_product(const Species& species) {
    return !species.condensed || phase_of(species).liquid;
}

NoSolData make_nosol_data(const ElementVector& inventory, double minimum_K, const std::vector<Species>& catalog,
                          const NoSolCarbonOptions& carbon, const CalculationBudget* budget,
                          NoSolCoverage coverage, const std::vector<std::string>& excluded_liquids) {
    if(budget) budget->checkpoint();
    if (!std::isfinite(minimum_K) || minimum_K <= 0)
        fail(NoSolDataErrorKind::invalid_input, "Minimum temperature must be finite and positive");
    bool any = false;
    for (double n : inventory) {
        if (!std::isfinite(n) || n < 0) fail(NoSolDataErrorKind::invalid_input, "Invalid elemental inventory");
        any = any || n > 0;
    }
    if (!any) fail(NoSolDataErrorKind::invalid_input, "Empty elemental inventory");
    if (carbon.enable_builtin_carbon_liquid && &catalog != &nasa_species())
        fail(NoSolDataErrorKind::invalid_input, "Carbon liquid opt-in requires the original builtin NASA catalog");

    std::vector<const Species*> compatible, solids, liquids;
    std::set<std::string> names;
    for (const auto& s : catalog) {
        if(budget) budget->checkpoint();
        bool matches = true, has_atoms = false;
        for (std::size_t i = 0; i < element_count; ++i) {
            const double n = s.atoms[i];
            if (!std::isfinite(n) || n < 0) fail(NoSolDataErrorKind::malformed_catalog, "Invalid atoms: " + s.name);
            has_atoms = has_atoms || n > 0;
            if (n > 0 && inventory[i] == 0) matches = false;
        }
        // Electrons are the sole supported particle without an elemental formula.
        const bool electron = s.name == "e-" && !s.condensed && s.charge == -1 && !has_atoms;
        if (s.name == "e-" && !electron)
            fail(NoSolDataErrorKind::malformed_catalog, "Invalid electron record");
        if (!matches) continue;
        if (s.name.empty() || (!has_atoms && !electron) || !names.insert(s.name).second)
            fail(NoSolDataErrorKind::malformed_catalog, "Empty atoms/name or duplicate species: " + s.name);
        compatible.push_back(&s);
        if (s.condensed) {
            if (s.charge != 0) fail(NoSolDataErrorKind::malformed_catalog, "Charged condensed phase: " + s.name);
            if (phase_of(s).liquid) liquids.push_back(&s); else solids.push_back(&s);
        }
    }

    NoSolData result;
    std::optional<Species> extra_carbon;
    const bool has_graphite=std::any_of(solids.begin(),solids.end(),[](const Species* s){return s->name=="C(gr)";});
    const bool has_carbon_liquid=std::any_of(liquids.begin(),liquids.end(),[](const Species* s){return phase_of(*s).base=="C";});
    if (carbon.enable_builtin_carbon_liquid && has_graphite && !has_carbon_liquid) {
        if (!std::isfinite(carbon.maximum_K) || carbon.maximum_K < minimum_K || minimum_K < nosol_carbon_minimum_K ||
            carbon.maximum_K > nosol_carbon_maximum_K)
            fail(NoSolDataErrorKind::incomplete_coverage,"Experimental carbon liquid requires the complete requested range within 200–6000 K");
        if (names.count("C(L)")) fail(NoSolDataErrorKind::malformed_catalog,"Carbon liquid name conflict");
        auto created=carbon_liquid(); extra_carbon=std::move(created.first); result.carbon_model=std::move(created.second);
        compatible.push_back(&*extra_carbon); liquids.push_back(&*extra_carbon);
    }
    for (const auto* solid : solids) {
        if(budget) budget->checkpoint();
        const auto solid_phase = phase_of(*solid);
        std::vector<const Species*> matching;
        bool name_conflict = false;
        for (const auto* liquid : liquids) {
            if(budget) budget->checkpoint();
            if (phase_of(*liquid).base != solid_phase.base) continue;
            if (liquid->atoms == solid->atoms) matching.push_back(liquid);
            else name_conflict = true;
        }
        if (name_conflict) fail(NoSolDataErrorKind::malformed_catalog, "Conflicting chemical identity: " + solid->name);
        if (matching.empty()) fail(NoSolDataErrorKind::missing_liquid, "No matching liquid for " + solid->name);
        if (matching.size() != 1) fail(NoSolDataErrorKind::ambiguous_liquid, "Multiple matching liquids for " + solid->name);
        result.mappings.push_back({solid->name, matching.front()->name});
    }

    for (const auto* s : compatible) {
        if(budget) budget->checkpoint();
        if (!s->condensed) { result.species.push_back(*s); continue; }
        if (!phase_of(*s).liquid) continue;
        Species liquid = *s;
        validate_liquid(liquid);
        const bool above_range = minimum_K > liquid.intervals.back().maximum_K;
        // Keep excluded rows for DEL identity checks. Their fits will not be evaluated.
        if (above_range && coverage != NoSolCoverage::direct_points &&
            std::find(excluded_liquids.begin(),excluded_liquids.end(),liquid.name)==excluded_liquids.end())
            fail(NoSolDataErrorKind::incomplete_coverage, "Minimum temperature above liquid data: " + liquid.name);
        const double edge = liquid.intervals.front().minimum_K;
        for (std::size_t i = 0; i < liquid.intervals.size(); ++i) {
            const auto& range = liquid.intervals[i];
            Species isolated = liquid;
            isolated.intervals = {range};
            checked_properties(isolated, range.minimum_K);
            checked_properties(isolated, range.maximum_K);
            if (i) {
                Species previous = liquid;
                previous.intervals = {liquid.intervals[i - 1]};
                const auto before = checked_properties(previous, range.minimum_K);
                const auto after = checked_properties(isolated, range.minimum_K);
                // Rounded source coefficients can produce small fit residuals.
                const auto consistent = [](double a, double b, double scale) {
                    return std::abs(a - b) <= 1e-5 * std::max({scale, std::abs(a), std::abs(b)});
                };
                if (!consistent(before.h_J_mol, after.h_J_mol, gas_constant * range.minimum_K) ||
                    !consistent(before.s_J_mol_K, after.s_J_mol_K, gas_constant) ||
                    !consistent(before.g_rt, after.g_rt, 1.0))
                    fail(NoSolDataErrorKind::incomplete_coverage, "Discontinuous liquid source data: " + liquid.name);
            }
        }
        if (!above_range && minimum_K >= edge) checked_properties(liquid, minimum_K);
        if (minimum_K < edge) {
            const auto original = checked_properties(liquid, edge);
            Interval extension{minimum_K, edge, {}};
            extension.origin=IntervalOrigin::nosol_constant_cp_extension;
            extension.coefficients[2] = original.cp_J_mol_K / gas_constant;
            extension.coefficients[7] = original.h_J_mol / gas_constant - extension.coefficients[2] * edge;
            extension.coefficients[8] = original.s_J_mol_K / gas_constant - extension.coefficients[2] * std::log(edge);
            if (!std::all_of(extension.coefficients.begin(), extension.coefficients.end(), [](double a) { return std::isfinite(a); }))
                fail(NoSolDataErrorKind::numerical_failure, "Overflow in extension: " + liquid.name);
            Species extrapolated = liquid;
            extrapolated.intervals = {extension};
            const auto at_edge = checked_properties(extrapolated, edge);
            checked_properties(extrapolated, minimum_K);
            if (!close(original.cp_J_mol_K, at_edge.cp_J_mol_K) || !close(original.h_J_mol, at_edge.h_J_mol) ||
                !close(original.s_J_mol_K, at_edge.s_J_mol_K) || !close(original.g_rt, at_edge.g_rt))
                fail(NoSolDataErrorKind::numerical_failure, "Discontinuous continuation: " + liquid.name);
            liquid.intervals.insert(liquid.intervals.begin(), extension);
            liquid.reference += " [experimental constant-Cp extrapolation below source fit]";
            result.extrapolations.push_back({liquid.name, edge, minimum_K});
        }
        result.species.push_back(std::move(liquid));
    }
    std::string missing;
    std::size_t count = 0;
    for (std::size_t i = 0; i < element_count; ++i) {
        if (inventory[i] > 0 && std::none_of(result.species.begin(), result.species.end(),
                [i](const Species& s) { return s.atoms[i] > 0; })) {
            if (count) missing += ", ";
            ++count;
            missing += element_symbols[i];
        }
    }
    if (count) {
        const std::string source = is_nasa_catalog(catalog) ? "В базе NASA" : "В выбранной базе";
        fail(NoSolDataErrorKind::incomplete_coverage, source + " нет подходящих газов или жидкостей " +
             (count == 1 ? "с элементом " : "с элементами ") + missing + ".");
    }
    return result;
}
}
