#pragma once
#include "thermo.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <cmath>
#include <string>
#include <vector>
namespace ethermo {
struct MXActiveSetStall : std::runtime_error { using std::runtime_error::runtime_error; };
// An inactive phase is too close to saturation to certify its stability.
struct MXPhaseIndeterminate : std::runtime_error {
    MXPhaseIndeterminate():std::runtime_error("phase stability indeterminate") {}
};
// Each condensed group is an ideal solution; a one-species group is a pure phase.
// Groups and gas may not repeat any species identity. No ions, FIX or volume input.
struct IdealTPRequest {
    double temperature_K{}, pressure_Pa{};
    ElementVector element_moles{};
    std::vector<std::string> gas_species;
    std::vector<std::vector<std::string>> condensed_groups;
    const CalculationBudget* budget{};
};
struct IdealTPResult {
    Result result;
    // Parallel to result.amounts: 0 = gas, i+1 = condensed_groups[i].
    std::vector<std::size_t> phase_indices;
};
IdealTPResult solve_ideal_tp(const IdealTPRequest&, const std::vector<Species>&);
namespace detail {
// A vapour start can remove the condensed phase and then immediately
// add it again near saturation. For two monatomic components, start
// once from the all-condensed composition. The next iteration tests
// gas stability and the full equilibrium equations as usual.
template<class Phases>
bool start_condensed_binary(const Phases& phases,const std::vector<double>& b,
        std::vector<double>& lambda,std::vector<double>& phase_n,std::vector<std::size_t>& active) {
    if(phases.size()!=2 || b.size()!=2 || phases[1].members.size()!=2)return false;
    const auto& left=phases[1].members[0].a;
    const auto& right=phases[1].members[1].a;
    if(!((left[0]==1 && left[1]==0 && right[0]==0 && right[1]==1) ||
         (left[0]==0 && left[1]==1 && right[0]==1 && right[1]==0)))return false;
    active={1};
    phase_n={0,b[0]+b[1]};
    for(const auto& sp:phases[1].members) {
        const auto i=sp.a[0]==1?0:1;
        lambda[i]=sp.g+std::log(b[i]/phase_n[1]);
    }
    return true;
}
// Gas moles and both solution amounts, in component order.
using BinaryVolumeStart = std::array<double,3>;
IdealTPResult retry_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const BinaryVolumeStart&);
IdealTPResult retry_ion_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const BinaryVolumeStart&);
// The last representable pressures can straddle the requested volume.
// Use PV/RT only as a gas amount estimate. Both kernels still check the
// complete TP equations, phase stability, dual gap, balances and properties.
template<class Kernel,class Phases>
auto retry_binary_volume(Kernel& kernel,const Phases& phases,std::vector<double> b,
                         const BinaryVolumeStart& amounts) {
    if(phases.size()!=2 || phases[1].members.size()!=2 || b.size()!=2)
        throw TPNumericalError("Invalid binary volume start");
    const double scale=(std::max)(b[0],b[1]);
    for(auto& n:b) {
        n/=scale;
        if(!std::isfinite(n) || n<=1e-12)throw TPNumericalError("Invalid binary inventory");
    }
    for(double n:amounts)if(!(n/scale>0) || !std::isfinite(n/scale))
        throw TPNumericalError("Invalid binary phase amount");
    // Each positive component imposes a_i · lambda = g_i + log(x_i).
    // Solve with the actual stoichiometry, including molecular components.
    const auto& left=phases[1].members[0];
    const auto& right=phases[1].members[1];
    const double n1=amounts[1]/scale,n2=amounts[2]/scale,total=n1+n2;
    auto lambda=kernel.linear({left.a,right.a},
        {left.g+std::log(n1/total),right.g+std::log(n2/total)});
    std::vector<double> phase_n{amounts[0]/scale,total};
    return kernel.solve_active(phases,b,scale,std::move(lambda),std::move(phase_n),{0,1},0,true);
}
// Given a verified pure-phase result, check the two consecutive condensed
// components at offset and offset+1 as a single absent ideal solution.
bool stable_without_binary(const Result&,std::size_t offset,const std::vector<Species>&,
                           const CalculationBudget* budget);
}
}
