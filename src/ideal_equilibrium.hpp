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
// Verified equilibrium probes have different active phase sets. Recheck
// smaller brackets independently without interpolating across the change.
struct MXPhaseMismatch : std::runtime_error { using std::runtime_error::runtime_error; };
struct MXActiveSetStall : PhaseRefinementError { using PhaseRefinementError::PhaseRefinementError; };
// A trial gas or solution partition can underflow before convergence.
struct MXPartitionUnderflow : std::runtime_error { using std::runtime_error::runtime_error; };
// A failed trace check takes different restart paths in the two solvers.
inline constexpr char mx_trace_balance_failure[]="MX trace balance failed verification";
// An inactive phase is too close to saturation to certify its stability.
struct MXPhaseIndeterminate : PhaseRefinementError {
    MXPhaseIndeterminate():PhaseRefinementError("phase stability indeterminate") {}
};
// Each condensed group is an ideal solution; a one-species group is a pure phase.
// Groups and gas may not repeat any species identity. No ions, FIX or volume input.
namespace detail { struct FixedPhaseFeed; }
struct IdealTPRequest {
    double temperature_K{}, pressure_Pa{};
    ElementVector element_moles{};
    std::vector<std::string> gas_species;
    std::vector<std::vector<std::string>> condensed_groups;
    const CalculationBudget* budget{};
    const detail::FixedPhaseFeed* pinned_feed{}; // Non-owning, for elemental projections after FIX.
    bool allow_negligible_traces{};
};
namespace detail {
bool needs_molecular_seed(const IdealTPRequest&,const std::vector<Species>&,
                          const std::vector<const Species*>& ordered={});
Result neutral_mx_seed(const IdealTPRequest&,const std::vector<Species>&,double gas_estimate=0);
inline bool retry_mx_start(const PhaseRefinementError& error,const IdealTPRequest& request) {
    if(dynamic_cast<const TPSingularError*>(&error))return true;
    const auto& groups=request.condensed_groups;
    return dynamic_cast<const MXActiveSetStall*>(&error) &&
           std::count_if(groups.begin(),groups.end(),[](const auto& g){return g.size()>1;})==2;
}
}
struct IdealTPResult {
    Result result;
    // Parallel to result.amounts: 0 = gas, i+1 = condensed_groups[i].
    std::vector<std::size_t> phase_indices;
};
IdealTPResult solve_ideal_tp(const IdealTPRequest&, const std::vector<Species>&);
namespace detail {
// A positive binary solution fixes the element potentials through
// a_i · lambda = g_i + log(x_i) for both species, including molecules.
template<class Kernel,class Phases>
auto binary_potentials(Kernel& kernel,const Phases& phases,double n1,double n2) {
    const auto& left=phases[1].members[0];
    const auto& right=phases[1].members[1];
    const double total=n1+n2;
    if(!(n1>0 && n2>0 && std::isfinite(total)))throw TPSingularError("singular");
    auto lambda=kernel.linear({left.a,right.a},
        {left.g+std::log(n1/total),right.g+std::log(n2/total)});
    if(!std::isfinite(lambda[0]) || !std::isfinite(lambda[1]))throw TPSingularError("singular");
    return lambda;
}

// A strongly bound gas molecule can make the initial gas Jacobian
// singular. Solve the two element balances for the all-condensed start.
// The next active-set step must still test vapour stability and all KKT
// conditions. Do not start on a missing or negative component.
template<class Kernel,class Phases>
bool start_condensed_binary(Kernel& kernel,const Phases& phases,const std::vector<double>& b,
        std::vector<double>& lambda,std::vector<double>& phase_n,std::vector<std::size_t>& active) {
    if(phases.size()!=2 || b.size()!=2 || phases[1].members.size()!=2)return false;
    const auto& left=phases[1].members[0].a;
    const auto& right=phases[1].members[1].a;
    try {
        const auto n=kernel.linear({{left[0],right[0]},{left[1],right[1]}},b);
        lambda=binary_potentials(kernel,phases,n[0],n[1]);
        phase_n={0,n[0]+n[1]};
        active={1};
        return true;
    } catch(const TPSingularError&) {return false;}
}
// Gas moles and both solution amounts, in component order.
using BinaryVolumeStart = std::array<double,3>;
IdealTPResult retry_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const BinaryVolumeStart&);
IdealTPResult retry_ion_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const BinaryVolumeStart&);
IdealTPResult retry_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const Result&);
IdealTPResult retry_ion_ideal_tp(const IdealTPRequest&,const std::vector<Species>&,const Result&);
// Use a checked TP state only as the initial guess. Recompute the gas
// pressure, amounts and stability with the specified volume held fixed.
IdealTPResult retry_ideal_tv(const IdealTPRequest&,const std::vector<Species>&,double,const Result&);
IdealTPResult retry_ion_ideal_tv(const IdealTPRequest&,const std::vector<Species>&,double,const Result&);
// A direct saturation calculation avoids inverting a pressure jump
// or a numerically flat vapor-pressure curve above two solutions.
IdealTPResult saturated_solution_tv(const IdealTPRequest&,const std::vector<Species>&,double volume);
IdealTPResult saturated_ion_solution_tv(const IdealTPRequest&,const std::vector<Species>&,double volume);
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
    const double n1=amounts[1]/scale,n2=amounts[2]/scale,total=n1+n2;
    auto lambda=binary_potentials(kernel,phases,n1,n2);
    std::vector<double> phase_n{amounts[0]/scale,total};
    return kernel.solve_active(phases,b,scale,std::move(lambda),std::move(phase_n),{0,1},0,true);
}
// Check active chemical potentials and all inactive affinities from
// atomic gas amounts, using the original unshifted thermodynamic data.
std::optional<double> binary_phase_residual(const Result&,std::size_t offset,
    const std::vector<Species>&,const CalculationBudget* budget,bool projected=false);
// Given a verified pure-phase result, check the two consecutive condensed
// components at offset and offset+1 as a single absent ideal solution.
bool stable_without_binary(const Result&,std::size_t offset,const std::vector<Species>&,
                           const CalculationBudget* budget);
}
}
