#include "mx_tv.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ethermo {
namespace {
struct FixedIonGas {
    const std::vector<std::pair<std::string,double>>& species;
    const ElementVector& total;
};
}
static IdealTPResult solve_volume(const IdealTVRequest& r,const std::vector<Species>& data,bool ionized,
                                  const FixedIonGas* fixed=nullptr,const detail::MXPressureRetry* retry=nullptr) {
    const auto checkpoint=[&](){if(r.budget)r.budget->checkpoint();};checkpoint();
    if(!std::isfinite(r.temperature_K)||r.temperature_K<=0||!std::isfinite(r.volume_m3)||r.volume_m3<=0||r.gas_species.empty())
        throw std::invalid_argument("Ideal V,T requires positive temperature and gas volume, and gas candidates");
    IdealTPRequest q;q.temperature_K=r.temperature_K;q.element_moles=r.element_moles;
    q.gas_species=r.gas_species;q.condensed_groups=r.condensed_groups;q.budget=r.budget;q.pinned_feed=r.pinned_feed;
    q.allow_negligible_traces=r.allow_negligible_traces;
    struct Probe {double logp, residual;IdealTPResult state;};
    const double minlog=std::log(std::numeric_limits<double>::min()),maxlog=std::log(std::numeric_limits<double>::max());
    size_t members=0,solutions=0;
    for(const auto& group:q.condensed_groups)if(group.size()>1) {
        ++solutions;
        members+=group.size();
    }
    const bool molecular=!fixed && solutions && detail::needs_molecular_seed(q,data);
    const bool reuse_pressure=(retry && solutions==2) || (fixed && solutions>0) || molecular;
    std::optional<Result> previous;
    auto probe=[&](double logp,const detail::BinaryVolumeStart* seed=nullptr) {
        checkpoint();if(!std::isfinite(logp)||logp<minlog||logp>maxlog)throw TPNumericalError("Ideal V,T pressure is not representable");
        q.pressure_Pa=std::exp(logp);if(!std::isfinite(q.pressure_Pa)||q.pressure_Pa<std::numeric_limits<double>::min())throw TPNumericalError("Ideal V,T pressure is not representable");
        IdealTPResult value;
        // A verified gas from the previous pressure supplies element
        // potentials. Recheck all phases at the new pressure and fall
        // back to a fresh start if this active set is no longer viable.
        if(previous && !seed)try {
            value=fixed ? detail::retry_ion_ideal_tp(q,data,fixed->species,fixed->total,*previous) :
                  ionized ? detail::retry_ion_ideal_tp(q,data,*previous) :
                            detail::retry_ideal_tp(q,data,*previous);
        } catch(const std::runtime_error&) {
            checkpoint();
            previous.reset();
        }
        if(!previous || seed) {
            if(fixed)value=solve_ion_ideal_tp(q,data,fixed->species,fixed->total);
            else if(seed)value=ionized ? detail::retry_ion_ideal_tp(q,data,*seed) : detail::retry_ideal_tp(q,data,*seed);
            else try {
                value=ionized ? solve_ion_ideal_tp(q,data) : solve_ideal_tp(q,data);
            } catch(const PhaseRefinementError& error) {
                if(!retry || !detail::retry_mx_start(error,q))throw;
                checkpoint();
                auto recovered=(*retry)(q);
                if(!recovered || recovered->result.temperature_K!=q.temperature_K ||
                   recovered->result.pressure_Pa!=q.pressure_Pa || recovered->result.ionized!=ionized ||
                   recovered->phase_indices.size()!=recovered->result.amounts.size())throw;
                value=std::move(*recovered);
            }
        }
        checkpoint();
        if(reuse_pressure)previous=value.result;
        const double volume=value.result.properties.ideal_gas_volume_m3;
        if(!std::isfinite(volume)||volume<0)throw TPNumericalError("Ideal V,T gas volume is invalid");
        return Probe{logp,volume==0?-std::numeric_limits<double>::infinity():std::log(volume)-std::log(r.volume_m3),std::move(value)};
    };
    constexpr double tolerance=1e-10, step=.69314718055994530942;
    auto finish=[&](Probe p) {
        checkpoint();double gas=0;for(size_t i=0;i<p.state.result.amounts.size();++i)if(p.state.phase_indices[i]==0)gas+=p.state.result.amounts[i].moles;
        if(!std::isfinite(gas)||gas<=0||!std::isfinite(p.residual)||std::abs(p.residual)>tolerance)
            throw TPNumericalError("Ideal V,T gas volume balance failed");
        const double eos=std::log(gas)+std::log(gas_constant)+std::log(r.temperature_K)-std::log(r.volume_m3);
        if(!std::isfinite(eos)||std::abs(eos-p.logp)>tolerance)throw TPNumericalError("Ideal V,T equation of state failed");
        return std::move(p.state);
    };
    // The total gas amount can jump from zero to a macroscopic
    // value at saturation. Balance the vapor at the requested V
    // before attempting an inversion of the pressure curve.
    const auto active_count=std::count_if(r.element_moles.begin(),r.element_moles.end(),[](double n){return n>0;});
    // Only the paired solution solver accounts for the independent
    // amount equations of prescribed ions at a given volume.
    // Two independent solution components can fix both elemental
    // potentials without an extra carrier. Additional pure phases
    // remain in the saturation calculation and stability checks.
    const bool binary_only=r.condensed_groups.size()==1 && r.condensed_groups.front().size()==2;
    // Two solutions with one fewer component than feed elements
    // can leave just a trace of saturated gas carrying the remaining
    // balance. A direct V,T trial avoids subtracting adjacent pressures.
    // An additional element can be carried only by the gas while
    // a pure condensate fixes the last solution-related potential.
    const bool paired_volume=solutions==2 && members<static_cast<size_t>(active_count);
    const bool binary_volume=!fixed &&
        (((active_count==2 || active_count==3) &&
          std::any_of(r.condensed_groups.begin(),r.condensed_groups.end(),[](const auto& g){return g.size()==2;})) ||
         (binary_only && retry && active_count>3));
    const bool ternary_volume=!fixed && active_count==4 && solutions==1 && members==3 && r.condensed_groups.size()>=2;
    const auto refine_ternary=[&](const Result& seed) {
        auto state=ionized ? detail::retry_ion_ideal_tv(q,data,r.volume_m3,seed) :
                             detail::retry_ideal_tv(q,data,r.volume_m3,seed);
        const double volume=state.result.properties.ideal_gas_volume_m3;
        return finish({std::log(state.result.pressure_Pa),std::log(volume)-std::log(r.volume_m3),std::move(state)});
    };
    // The first pressure inversion failed. A ternary solution and a
    // pure condensate may leave almost no gas at the first pressure.
    // Find a vapor-rich starting state on the same pressure grid, then
    // solve again at fixed V. No pressure sample is a substitute for it.
    if(retry && ternary_volume) {
        q.pressure_Pa=standard_pressure;
        for(unsigned i=0;i<16;++i,q.pressure_Pa*=.5) {
            checkpoint();
            try {
                const auto seed=ionized ? solve_ion_ideal_tp(q,data) : solve_ideal_tp(q,data);
                if(seed.result.properties.ideal_gas_volume_m3<r.volume_m3)continue;
                return refine_ternary(seed.result);
            } catch(const std::runtime_error&) {
                checkpoint();
            }
        }
    }
    if(paired_volume || binary_volume) {
        q.pressure_Pa=standard_pressure;
        try {
            auto state=fixed ? detail::saturated_ion_solution_tv(q,data,r.volume_m3,fixed->species,fixed->total) :
                       ionized ? detail::saturated_ion_solution_tv(q,data,r.volume_m3) :
                                 detail::saturated_solution_tv(q,data,r.volume_m3);
            const double volume=state.result.properties.ideal_gas_volume_m3;
            return finish({std::log(state.result.pressure_Pa),std::log(volume)-std::log(r.volume_m3),std::move(state)});
        } catch(const std::runtime_error&) {
            // An unsaturated state may still be found by pressure inversion.
            checkpoint();
        }
    }
    // With a third element in the feed a binary solution may need a
    // pressure search at every activity probe. Only interpolate within
    // a bracket in which both endpoints still contain the solution.
    const bool interpolate_binary=binary_only && active_count==3 && !ionized && !retry && !reuse_pressure && !r.pinned_feed;
    const auto has_binary=[&](const Probe& p) {
        const auto& a=p.state.result.amounts;
        const auto g=r.gas_species.size();
        return a.size()==g+2 && a[g].moles>0 && a[g+1].moles>0;
    };
    auto first=probe(std::log(standard_pressure));
    if(std::abs(first.residual)<=tolerance)return finish(std::move(first));
    Probe lo=first,hi=first;bool bracketed=false;
    for(unsigned i=1;i<=128;++i){checkpoint();
        if(first.residual>0){hi=probe(first.logp+i*step);if(hi.residual<=0){bracketed=true;break;}}
        else {lo=probe(first.logp-i*step);if(lo.residual>=0){bracketed=true;break;}}
    }
    if(!bracketed)throw TPNumericalError("Ideal V,T pressure root not bracketed");
    for(unsigned i=0;i<200;++i){checkpoint();double mid=lo.logp+(hi.logp-lo.logp)/2;
        if(mid==lo.logp||mid==hi.logp) {
            // At low vapour pressure one ulp of log(P) can change the
            // equilibrium gas amount by more than the volume tolerance.
            // Never use this retry across the disappearance of a phase.
            const size_t g=r.gas_species.size();
            if(!fixed && r.condensed_groups.size()==1 && r.condensed_groups[0].size()==2 &&
               std::count_if(r.element_moles.begin(),r.element_moles.end(),[](double n){return n>0;})==2 &&
               std::isfinite(hi.residual) &&
               (std::min)(std::abs(lo.residual),std::abs(hi.residual))<1e-8 &&
               lo.state.result.amounts[g].moles>0 && lo.state.result.amounts[g+1].moles>0 &&
               hi.state.result.amounts[g].moles>0 && hi.state.result.amounts[g+1].moles>0) {
                const auto& edge=std::abs(lo.residual)<std::abs(hi.residual)?lo:hi;
                const auto& state=edge.state.result;
                const detail::BinaryVolumeStart seed{state.pressure_Pa*r.volume_m3/(gas_constant*r.temperature_K),
                    state.amounts[g].moles,state.amounts[g+1].moles};
                try {return finish(probe(edge.logp,&seed));}
                catch(const std::runtime_error&) {
                    // A failed alternative start does not invalidate either
                    // verified endpoint or change the original diagnosis.
                    checkpoint();
                }
            }
            if(ternary_volume) {
                // Both endpoints are verified. Test the fixed-volume
                // equations before giving up at adjacent log pressures.
                for(const auto* edge:{&lo,&hi})try {
                    return refine_ternary(edge->state.result);
                } catch(const std::runtime_error&) {checkpoint();}
            }
            throw MXPressureResolutionError();
        }
        // With prescribed ions or two solutions a TP probe can require several active-set
        // starts. Interpolate the log-volume residual inside its bracket
        // and bisect regularly to guarantee progress even near saturation.
        const double midpoint=mid;
        const bool same_binary=interpolate_binary && has_binary(lo) && has_binary(hi);
        if((fixed || reuse_pressure || same_binary) && i%3!=2 && std::isfinite(hi.residual)) {
            const double weight=lo.residual/(lo.residual-hi.residual);
            const double guess=lo.logp+weight*(hi.logp-lo.logp);
            if(guess>lo.logp && guess<hi.logp)mid=guess;
        }
        // Interpolation across the loss of a solution can land in the
        // narrow pressure band where phase stability is indeterminate.
        // Move the trial into either half of the same bracket. Never
        // use an unresolved state for a residual or as the final result.
        const auto refine=[&]() -> Probe {
            if(same_binary && mid!=midpoint) {
                try {return probe(mid);}
                catch(const PhaseRefinementError&) {
                    checkpoint();
                    return probe(midpoint);
                }
            }
            try {return probe(mid);}
            catch(const MXPhaseIndeterminate&) {
                if(!fixed && !molecular)throw;
                checkpoint();
                for(double end:{hi.logp,lo.logp}) {
                    const double trial=mid+(end-mid)/2;
                    if(trial==mid || trial==end)continue;
                    try {return probe(trial);}
                    catch(const MXPhaseIndeterminate&) {checkpoint();}
                }
                throw;
            }
        };
        auto p=refine();
        if(std::abs(p.residual)<=tolerance)return finish(std::move(p));
        if(p.residual>0)lo=std::move(p);else hi=std::move(p);
    }
    throw TPNumericalError("Ideal V,T pressure iteration limit");
}
IdealTPResult solve_ideal_tv(const IdealTVRequest& r,const std::vector<Species>& data) {
    return solve_volume(r,data,false);
}
IdealTPResult solve_ion_ideal_tv(const IdealTVRequest& r,const std::vector<Species>& data) {
    return solve_volume(r,data,true);
}
IdealTPResult solve_ion_ideal_tv(const IdealTVRequest& r,const std::vector<Species>& data,
                                const std::vector<std::pair<std::string,double>>& fixed,
                                const ElementVector& total) {
    const FixedIonGas gas{fixed,total};
    return solve_volume(r,data,true,&gas);
}
IdealTPResult detail::solve_mx_tv_with_retry(const IdealTVRequest& r,const std::vector<Species>& data,
                                             bool ionized,const MXPressureRetry& retry) {
    return solve_volume(r,data,ionized,nullptr,&retry);
}
IdealTPResult detail::solve_ion_pure_tv(const IdealTVRequest& r,const std::vector<Species>& data) {
    for(const auto& group:r.condensed_groups) {
        if(r.budget)r.budget->checkpoint();
        if(group.size()!=1)throw std::invalid_argument("Ionized V,T requires pure condensed phases");
    }
    return solve_ion_ideal_tv(r,data);
}
}
