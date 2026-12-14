#include "thermo.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ethermo {

const std::vector<Species>& nasa_species() {
    static const std::vector<Species> table{
#include "nasa_data.inc"
    };
    return table;
}

const Species& find_species(const std::vector<Species>& data, const std::string& name) {
    const auto it = std::find_if(data.begin(), data.end(),
                                 [&](const Species& s) { return s.name == name; });
    if (it == data.end()) throw std::runtime_error("Unknown or unavailable species: " + name);
    return *it;
}

const Interval* thermo_interval_at(const Species& species,double t) {
    const Interval* selected=nullptr;
    for (const auto& range : species.intervals) {
        if (t>=range.minimum_K && t<=range.maximum_K) {
            if (!selected || range.astra_row<=selected->astra_row) selected=&range;
            if (species.reference=="local_astra_bas_unverified") break;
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
    const auto& a = selected->coefficients;
    const double t2 = t*t, t3 = t2*t, t4 = t3*t, logt = std::log(t);
    const double cp_r = a[0]/t2 + a[1]/t + a[2] + a[3]*t + a[4]*t2 + a[5]*t3 + a[6]*t4;
    const double h_rt = -a[0]/t2 + a[1]*logt/t + a[2] + a[3]*t/2 + a[4]*t2/3
                        + a[5]*t3/4 + a[6]*t4/5 + a[7]/t;
    const double s_r = -a[0]/(2*t2) - a[1]/t + a[2]*logt + a[3]*t + a[4]*t2/2
                       + a[5]*t3/3 + a[6]*t4/4 + a[8];
    Properties p{cp_r*gas_constant, h_rt*gas_constant*t, s_r*gas_constant, h_rt-s_r};
    if (!std::isfinite(p.g_rt) || !std::isfinite(p.cp_J_mol_K) ||
        !std::isfinite(p.h_J_mol) || !std::isfinite(p.s_J_mol_K))
        throw std::runtime_error("Non-finite thermodynamic data for " + species.name);
    return p;
}

} // namespace ethermo
