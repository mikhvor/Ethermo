#include "thermo.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ethermo {

namespace {
// Build one batch at a time. A single initializer for the complete
// catalog can exhaust the default Windows stack before the first solve.
std::vector<Species> make_nasa_table(bool del_n2) {
#include "nasa_data.inc"
    std::vector<Species> table;
    table.reserve(species_count);
    for(auto add:append)add(table);
    if(del_n2)append_del_n2(table);
    return table;
}
} // namespace

const std::vector<Species>& nasa_species() {
    static const std::vector<Species> table=make_nasa_table(false);
    return table;
}

const std::vector<Species>& nasa_species_with_del_n2() {
    static const std::vector<Species> table=make_nasa_table(true);
    return table;
}

bool is_nasa_catalog(const std::vector<Species>& data) {
    return &data==&nasa_species() || &data==&nasa_species_with_del_n2();
}

const Species& find_species(const std::vector<Species>& data, const std::string& name) {
    const auto it = std::find_if(data.begin(), data.end(),
                                 [&](const Species& s) { return s.name == name; });
    if (it == data.end()) throw std::runtime_error("Unknown or unavailable species: " + name);
    return *it;
}

namespace {
bool binary_fit(const Species& species,const Interval& fit) {
    // In a prepared Incomp replacement, only the user's fits have row numbers.
    return species.reference=="local_astra_bas_unverified" || fit.astra_row==~0U;
}

// The verified BAS joins and their ±1 K edges are exact binary32 values.
// ASTRA compares T rounded down to binary32 with each edge. Using the
// next representable float for strict '>' keeps the original T for H and S
// and gives the inverse solver exactly the same branch boundaries.
std::array<double,4> transition_bounds(double join) {
    const auto after=[](double t) {
        return std::nextafter(static_cast<float>(t),std::numeric_limits<float>::infinity());
    };
    return {after(join-1.),join,after(join),join+1.};
}
} // namespace

bool astra_transition_join(const Species& species,double t) {
    if(!species.astra_transition_fits)return false;
    const auto& fits=*species.astra_transition_fits;
    for(std::size_t i=1;i<fits.size();++i)
        if(fits[i].minimum_K==t)return true;
    return false;
}

bool astra_transition_active(const Species& species,double t) {
    if(!species.astra_transition_fits)return false;
    const auto& fits=*species.astra_transition_fits;
    for(std::size_t i=1;i<fits.size();++i) {
        const auto edges=transition_bounds(fits[i].minimum_K);
        if(t>=edges[0] && t<edges[3]) {
            const auto* active=thermo_interval_at(species,t);
            return active && binary_fit(species,*active);
        }
    }
    return false;
}

std::vector<double> astra_transition_boundaries(const Species& species) {
    std::vector<double> cuts;
    if(species.astra_transition_fits) {
        const auto& fits=*species.astra_transition_fits;
        for(std::size_t i=1;i<fits.size();++i) {
            const auto edges=transition_bounds(fits[i].minimum_K);
            for(double edge:edges) {
                const auto* active=thermo_interval_at(species,edge);
                if(active && binary_fit(species,*active))cuts.push_back(edge);
            }
        }
    }
    return cuts;
}

std::optional<double> astra_upper_fit_limit(const Species& species,double t) {
    if(!species.astra_transition_fits)return {};
    const auto& fits=*species.astra_transition_fits;
    for(std::size_t i=1;i<fits.size();++i) {
        const auto edges=transition_bounds(fits[i].minimum_K);
        if(t<edges[1] || t>=edges[2])continue;
        const auto* active=thermo_interval_at(species,t);
        if(active && binary_fit(species,*active))return edges[2];
    }
    return {};
}

const Interval* thermo_interval_at(const Species& species,double t) {
    const Interval* selected=nullptr;
    for (const auto& range : species.intervals) {
        if (t>=range.minimum_K && t<=range.maximum_K) {
            const bool upper=selected && astra_transition_join(species,t) &&
                selected->maximum_K==t && range.minimum_K==t &&
                binary_fit(species,*selected) && binary_fit(species,range);
            // In an Incomp overlay the untagged BAS rows share the same
            // precedence. Retain the lower fit at every other BAS join.
            if (!selected || upper || range.astra_row<selected->astra_row ||
                (range.astra_row==selected->astra_row && !species.astra_transition_fits)) selected=&range;
            if (species.reference=="local_astra_bas_unverified" &&
                (t!=range.maximum_K || !astra_transition_join(species,t))) break;
        }
    }
    if(selected && (t==selected->minimum_K || t==selected->maximum_K)) {
        for(const auto& edge:species.astra_point_fits)
            if(t==edge.minimum_K && t==edge.maximum_K)return &edge;
    }
    return selected;
}

bool crosses_thermo_boundary(const Species& species,double t,double lo,double hi) {
    if (t<lo || t>hi || lo==hi) return false;
    if (t>lo && t<hi) return true;
    // At an endpoint only check continuity if the search also samples the
    // other side. The selected polynomial must match the property evaluator.
    const auto* at=thermo_interval_at(species,t);
    return !at || (t==lo ? at->maximum_K==t : at->minimum_K==t);
}

namespace {
Properties checked_properties(const Species& species,Properties p) {
    if (!std::isfinite(p.g_rt) || !std::isfinite(p.cp_J_mol_K) ||
        !std::isfinite(p.h_J_mol) || !std::isfinite(p.s_J_mol_K))
        throw std::runtime_error("Non-finite thermodynamic data for " + species.name);
    return p;
}

Properties polynomial_properties(const Species& species,const Interval& interval,double t) {
    const auto& a = interval.coefficients;
    const double t2 = t*t, t3 = t2*t, t4 = t3*t, logt = std::log(t);
    const double cp_r = a[0]/t2 + a[1]/t + a[2] + a[3]*t + a[4]*t2 + a[5]*t3 + a[6]*t4;
    const double h_rt = -a[0]/t2 + a[1]*logt/t + a[2] + a[3]*t/2 + a[4]*t2/3
                        + a[5]*t3/4 + a[6]*t4/5 + a[7]/t;
    const double s_r = -a[0]/(2*t2) - a[1]/t + a[2]*logt + a[3]*t + a[4]*t2/2
                       + a[5]*t3/3 + a[6]*t4/4 + a[8];
    return checked_properties(species,{cp_r*gas_constant, h_rt*gas_constant*t, s_r*gas_constant, h_rt-s_r});
}
} // namespace

Properties nasa_properties(const Species& species, double t) {
    if (!std::isfinite(t) || t <= 0) throw std::runtime_error("Temperature must be finite and positive");
    if (species.synthetic) {
        if (!std::isfinite(species.synthetic_g_rt)) throw std::runtime_error("Non-finite synthetic potential");
        // A temperature-independent g/(RT) has h=0, s=-R*g/(RT), cp=0.
        const double entropy = -gas_constant*species.synthetic_g_rt;
        if (!std::isfinite(entropy)) throw std::runtime_error("Non-finite synthetic properties");
        return {0.0, 0.0, entropy, species.synthetic_g_rt};
    }
    const auto* selected=thermo_interval_at(species,t);
    if (!selected) throw std::runtime_error("Temperature outside data interval for " + species.name);
    if (species.astra_transition_fits && binary_fit(species,*selected)) {
        const auto& fits=*species.astra_transition_fits;
        for(std::size_t i=1;i<fits.size();++i) {
            const auto edges=transition_bounds(fits[i].minimum_K);
            if(t<edges[0])break;
            if(t>=edges[3])continue;
            const auto upper=polynomial_properties(species,fits[i],t);
            // On the verified boundary ASTRA uses the upper polynomial alone.
            if(t>=edges[1] && t<edges[2])return upper;
            const auto lower=polynomial_properties(species,fits[i-1],t);
            const double weight=.5+.5*(t-edges[1]);
            const double dh=upper.h_J_mol-lower.h_J_mol;
            const double h=lower.h_J_mol+weight*dh;
            const double s=lower.s_J_mol_K+weight*(upper.s_J_mol_K-lower.s_J_mol_K);
            // The DOS reports use the enthalpy jump over 2 K for Cp,
            // except at the two low Fe joins. At 700 K Ni has a negative jump.
            double cp=.5*dh;
            if(species.name=="Fe(c)" && (edges[1]==800 || edges[1]==1042))cp=upper.cp_J_mol_K;
            if(species.name=="Ni(c)" && edges[1]==700)cp=std::abs(cp);
            return checked_properties(species,{cp,h,s,(h-t*s)/(gas_constant*t)});
        }
    }
    return polynomial_properties(species,*selected,t);
}

} // namespace ethermo
