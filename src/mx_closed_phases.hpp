#pragma once
#include "phase_balances.hpp"
#include <algorithm>
#include <cmath>
#include <optional>

namespace ethermo::detail {

// For fixed solution activities the remaining element potential u
// lies between the stability limits of the pure phases. At fixed P
// look for a witness that no vapor is stable. At fixed V the vapor
// must carry the entire projected excess, even when it is zero.
struct PairPartition {
    std::vector<double> potentials;
    std::vector<double> gas;
    double moles=0,logz=0;
};

template<class Kernel,class Phases>
std::optional<PairPartition> pair_partition(Kernel& kernel,const Phases& phases,
        const Request& req,const std::optional<double>& log_capacity,
        const PairedPhase* free,const std::vector<double>& base,
        const std::vector<size_t>& offset,size_t first,size_t pure,unsigned& iterations,bool defer_stability) {
    constexpr double margin=2e-8;
    double lower=-INFINITY,upper=INFINITY;
    if(free && !defer_stability)for(size_t p=first;p<phases.size();++p)if(p!=pure && phases[p].members.size()==1) {
        if(req.budget)req.budget->checkpoint();
        const auto& member=phases[p].members.front();
        double gap=member.g-margin;
        for(size_t j=0;j<base.size();++j)gap-=member.a[j]*base[j];
        const double slope=free->solid_difference[offset[p-first]];
        if(slope>0)upper=std::min(upper,gap/slope);
        else if(slope<0)lower=std::max(lower,gap/slope);
        else if(!(gap>0))return {};
    }
    if(!(lower<upper))return {};
    double step=1;
    for(unsigned attempt=0;attempt<96;++attempt) {
        if(req.budget)req.budget->checkpoint();
        ++iterations;
        const double u=std::isfinite(lower) ?
            (std::isfinite(upper)?lower/2+upper/2:lower+step) :
            (std::isfinite(upper)?upper-step:0.);
        if(!(u>lower && u<upper))return {};
        PairPartition result{base,{}};
        if(free)for(size_t j=0;j<free->direction.size();++j)
            result.potentials[j]+=u*free->direction[j];
        if(!first)return result;
        const auto gas=kernel.eval(phases.front(),result.potentials);
        if(!log_capacity && gas.logz<phases.front().target-margin)return result;
        if(log_capacity) {
            result.logz=gas.logz;
            result.moles=std::exp(gas.logz+*log_capacity);
            if(!(result.moles>0) || !std::isnormal(result.moles))return {};
            for(double fraction:gas.x)result.gas.push_back(fraction*result.moles);
            if(!free)return result;
        }
        if(!free)return {};
        // Pressure is convex in u, also after charge equilibration.
        // Its derivative is proportional to the projected gas amount.
        // Form signed sums from the individual species so that the trace
        // does not disappear in a subtraction of two bulk balances.
        const auto& weights=log_capacity ? result.gas : gas.x;
        double positive=std::max(0.,-free->target),negative=std::max(0.,free->target);
        for(size_t i=0;i<free->difference.size();++i) {
            const double term=free->difference[i]*weights[i];
            if(term>0)positive+=term;
            else negative-=term;
        }
        if(log_capacity && std::abs(positive-negative)<=1e-12*std::max(positive,negative))
            return result;
        if(positive>negative)upper=u;
        else if(positive<negative)lower=u;
        else return {};
        step*=2;
    }
    return {};
}

// At fixed temperature the equilibrium pressure decreases as the gas
// volume increases. Near saturation the slope can be almost zero. Use
// converged volumes only, and keep both sides of any bracket found.
struct VaporPressureSearch {
    struct Sample { double log_volume,gap; };
    std::optional<Sample> lower,upper,previous;
    unsigned count=0;

    double next(double x,double gap) {
        ++count;
        if(gap>0)lower=Sample{x,gap};
        else upper=Sample{x,gap};
        double trial=x+gap;
        if(previous && (previous->log_volume-x)*(previous->gap-gap)<0)
            trial=x-gap*(previous->log_volume-x)/(previous->gap-gap);
        previous=Sample{x,gap};
        if(lower && upper) {
            if(count%3==0 || !(lower->log_volume<trial && trial<upper->log_volume))
                trial=(lower->log_volume+upper->log_volume)/2;
        } else {
            // Limit an extrapolation along a nearly flat saturation
            // curve. Check the same phases at the new volume.
            trial=x+std::clamp(trial-x,-2.,2.);
        }
        return trial;
    }
};

// Two solutions can exhaust the feed exactly while leaving one element
// potential undetermined. A singular Newton matrix is then expected. The
// material balances fix each component once any vapor is subtracted.
// A pure condensate can also absorb an excess left by evaporation.
template<class Kernel,class Phases>
std::optional<typename Kernel::KernelResult> try_solution_phases(
        Kernel& kernel,Phases& phases,const Request& req,const std::vector<int>& elements,
        const std::vector<const Species*>& ordered,size_t gas_count,const std::vector<double>& feed,
        const FixedPhaseFeed* pinned_feed,const std::vector<size_t>& offset,std::vector<size_t> groups) {
    using Values=std::vector<double>;
    const size_t m=elements.size(),first=gas_count?1:0;
    const auto checkpoint=[&](){if(req.budget)req.budget->checkpoint();};
    const auto solutions=groups.size();
    std::vector<size_t> components;
    for(const auto p:groups)
        for(size_t i=offset[p-first];i<offset[p-first+1];++i)components.push_back(i);
    Values inventory=feed;
    const double scale=*std::max_element(inventory.begin(),inventory.end());
    for(double& b:inventory) {
        b/=scale;
        if(!(b>1e-12))return {};
    }
    try {
        const std::vector<const Species*> solids(ordered.begin()+gas_count,ordered.end());
        // A prescribed ion, and each neutral gas prescribed alongside it,
        // has its own amount coordinate after the physical elements.
        // Include these species in charge equilibrium, but not a second
        // time in the atom balances for the free inventory.
        const size_t fixed=feed.size()-m,free_gas=gas_count-fixed;
        const std::vector<const Species*> gases(ordered.begin(),ordered.begin()+free_gas);
        // For elements outside the trial solutions, start from the
        // neutral atom pressure. Molecular gases and any additional
        // pure phase are accounted for in the projected balances.
        Values carrier_seed(m);
        std::vector<size_t> carriers;
        if(components.size()+1<m) {
            for(size_t j=0;j<m;++j) {
                checkpoint();
                const auto e=elements[j];
                if(std::any_of(components.begin(),components.end(),[&](size_t i){return solids[i]->atoms[e]!=0;}))continue;
                bool atom=false;
                for(size_t k=0;k<free_gas;++k)if(gases[k]->atoms[e]) {
                    if(gases[k]->atoms[e]==1 && !gases[k]->charge &&
                       std::count_if(elements.begin(),elements.end(),[&](int a){return gases[k]->atoms[a]!=0;})==1) {
                        atom=true;
                        carrier_seed[j]=phases.front().members[k].g+std::log(feed[j]);
                    }
                }
                if(!atom)return {};
                carriers.push_back(j);
            }
            if(components.size()+carriers.size()+1!=m)return {};
        }
        // V * Pstd / (RT) converts dimensionless partial pressures to
        // moles. At specified P a gas-only element forces a vapor phase.
        // Start with just the carrier atoms and solve for V along with
        // their potentials. A prescribed V is never adjusted.
        double electrons=0,prescribed=0;
        for(size_t i=0;i<fixed;++i) {
            electrons+=ordered[free_gas+i]->charge*feed[m+i];
            prescribed+=feed[m+i];
        }
        std::optional<double> initial_capacity;
        if(req.volume_m3) {
            initial_capacity=std::log(standard_pressure)+std::log(*req.volume_m3)
                -std::log(gas_constant)-std::log(req.temperature_K);
        } else if(!carriers.empty() || fixed) {
            double atoms=prescribed+electrons;
            for(const auto j:carriers)atoms+=feed[j];
            if(!std::isfinite(atoms))return {};
            initial_capacity=std::log(atoms)-phases.front().target;
        }
        for(const auto j:carriers)carrier_seed[j]-=*initial_capacity;
        // Seed the charge potential with electrons compensating FIX.
        // All other ions participate in every subsequent partition.
        Values fixed_seed;
        if(fixed) {
            const auto electron=std::find_if(gases.begin(),gases.end(),[](const auto* s){return s->name=="e-";});
            if(electron==gases.end() || !(electrons>0))return {};
            const auto& gas=phases.front().members;
            const double phi=*initial_capacity-std::log(electrons)-gas[electron-gases.begin()].g;
            for(size_t i=0;i<fixed;++i)
                fixed_seed.push_back(gas[free_gas+i].g+std::log(feed[m+i])-*initial_capacity
                                     -ordered[free_gas+i]->charge*phi);
        }
        // The extra pure phase must pivot on the last free balance.
        // Its stoichiometry may change the carrier directions.
        const auto remaining=[&](const PhaseBalances& balances)->const PairedPhase* {
            for(const auto& row:balances.vapor)
                if(std::find(carriers.begin(),carriers.end(),row.row)==carriers.end())return &row;
            return nullptr;
        };
        const auto try_basis=[&](const PhaseBalances& balances,bool defer_stability=false)->std::optional<typename Kernel::KernelResult> {
            Values n(solids.size()),total(phases.size());
            std::vector<const PairedPhase*> rows(solids.size());
            for(const auto& row:balances.condensed) {
                checkpoint();
                const auto i=std::find_if(components.begin(),components.end(),[&](size_t k){
                    return row.solid_difference[k]!=0;
                });
                if(i==components.end() || rows[*i])return {};
                rows[*i]=&row;
                n[*i]=row.target/row.solid_difference[*i];
                // The extra pure phase has unit activity even when
                // only the loss to the gas makes its amount positive.
                if(initial_capacity && groups.size()>solutions && *i==components.back())n[*i]=0;
                else if(!(n[*i]>0) || !std::isnormal(n[*i]))return {};
            }
            const auto* free=remaining(balances);
            std::vector<const PairedPhase*> vapor(m);
            for(const auto& row:balances.vapor)vapor[row.row]=&row;
            for(const auto j:carriers)
                if(!vapor[j] || vapor[j]->direction[j]!=1 || !(vapor[j]->target>0))return {};
            Values carrier=carrier_seed,pinned=fixed_seed;
            auto log_capacity=initial_capacity;
            unsigned iterations=0;
            VaporPressureSearch pressure;
            // At a specified gas volume, pressures separated by one ulp
            // can imply entirely different amounts of vapor. Iterate the
            // solution activities with V held fixed, not the pressure.
            unsigned passes=0;
            while(++passes<=48) {
                Values base(m);
                for(const auto j:carriers)
                    for(size_t i=0;i<m;++i)base[i]+=carrier[j]*vapor[j]->direction[i];
                for(const auto p:groups) {
                    const size_t start=offset[p-first],end=offset[p-first+1];
                    total[p]=0;
                    for(size_t i=start;i<end;++i)total[p]+=n[i];
                    for(size_t i=start;i<end;++i) {
                        if(!rows[i])return {};
                        const double mu=phases[p].members[i-start].g+(end==start+1 ? 0. : std::log(n[i]/total[p]));
                        for(size_t j=0;j<m;++j)base[j]+=mu*rows[i]->direction[j]/rows[i]->solid_difference[i];
                    }
                }
                base.insert(base.end(),pinned.begin(),pinned.end());
                const auto pure=groups.size()>solutions ? groups.back() : phases.size();
                auto state=pair_partition(kernel,phases,req,log_capacity,free,base,offset,first,pure,iterations,defer_stability);
                if(!state)return {};
                if(log_capacity) {
                    bool settled=true;
                    // Correct each carrier potential for molecular species
                    // and ionization. Re-evaluate charge equilibrium and
                    // all other activities after each correction.
                    for(const auto j:carriers) {
                        double used=0,moment=0;
                        for(size_t k=0;k<free_gas;++k) {
                            const double a=vapor[j]->difference[k];
                            used+=a*state->gas[k];
                            moment+=a*a*state->gas[k];
                        }
                        if(!(used>0) || !std::isfinite(moment))return {};
                        const double target=vapor[j]->target;
                        if(std::abs(used-target)>2e-13*target) {
                            carrier[j]+=(std::log(target)-std::log(used))*(used/moment);
                            settled=false;
                        }
                    }
                    for(size_t i=0;i<fixed;++i) {
                        const double used=state->gas[free_gas+i],target=feed[m+i];
                        if(!(used>0))return {};
                        if(std::abs(used-target)>2e-13*target) {
                            pinned[i]+=std::log(target)-std::log(used);
                            settled=false;
                        }
                    }
                    for(size_t i:components) {
                        const auto& row=*rows[i];
                        double loss=0;
                        for(size_t k=0;k<free_gas;++k)loss+=row.difference[k]*state->gas[k];
                        // For a large vapor volume the initial saturation
                        // pressure can put more of a metal in the gas than
                        // is available. Use the current vapor/solid ratio
                        // for the next positive split of this balance.
                        const double stock=row.target/row.solid_difference[i];
                        const double evaporated=loss/row.solid_difference[i];
                        // A pure phase has unit activity. Once there is
                        // enough material, its balance gives n directly.
                        const bool direct=pure<phases.size() && i==components.back() && stock>evaporated;
                        const double next=!direct && stock>0 && evaporated>0 && n[i]>0 ?
                            stock/(1+evaporated/n[i]) : stock-evaporated;
                        if(!(next>0) || !std::isnormal(next))return {};
                        if(std::abs(next-n[i])>2e-13*n[i])settled=false;
                        n[i]=next;
                    }
                    if(!settled)continue;
                    if(!req.volume_m3) {
                        const double gap=state->logz-phases.front().target;
                        if(std::abs(gap)>2e-13) {
                            if(pressure.count>=64)return {};
                            const double next=pressure.next(*log_capacity,gap);
                            if(next==*log_capacity || !std::isfinite(next))return {};
                            for(const auto j:carriers)carrier[j]+=*log_capacity-next;
                            for(size_t i=0;i<fixed;++i)
                                pinned[i]+=(1.+ordered[free_gas+i]->charge)*(*log_capacity-next);
                            *log_capacity=next;
                            passes=0;
                            continue;
                        }
                    }
                    total.front()=state->moles;
                }
                auto active=groups;
                if(log_capacity)active.push_back(0);
                auto& x=state->potentials;
                for(size_t p:active) {
                    const double normalized=total[p]/scale;
                    if(!std::isnormal(normalized))return {};
                    x.push_back(normalized);
                }
                const auto verify=[&](const Phases& trial)->std::optional<typename Kernel::KernelResult> {
                    const auto y=kernel.trial(trial,inventory,active,x);
                    if(kernel.norm(y.residual)>1e-10)return {};
                    for(size_t p=0;p<trial.size();++p)if(!total[p]) {
                        const bool deferred_pure=defer_stability && p>=first && trial[p].members.size()==1;
                        if(!(y.phases[p].logz<trial[p].target-(deferred_pure ? 2e-8 : 1e-8)))return {};
                    }
                    return kernel.finish(trial,inventory,active,x,y,scale,iterations);
                };
                if(!req.volume_m3)return verify(phases);
                // Failed TV trials must not seed another phase set with
                // the pressure of an unverified state.
                auto trial=phases;
                trial.front().target=state->logz;
                auto result=verify(trial);
                if(result)phases.front().target=state->logz;
                return result;
            }
            return {};
        };
        const auto balances=phase_balances(req,elements,{gases,{}},{solids,{}},components,{},
                                          PhaseBalanceMode::solve,pinned_feed);
        const auto* free=remaining(balances);
        if(!free)return {};
        if(initial_capacity || free->target==0) {
            try {
                if(auto result=try_basis(balances))return result;
            } catch(const std::runtime_error&) {
                checkpoint();
            }
            if(!initial_capacity)return {};
        }
        // An excess as small as one ulp may require another pure phase.
        // Pivot on it too, so no small amount comes from subtracting two
        // rounded bulk amounts. Verify all competing phases as before.
        for(size_t p=first;p<phases.size();++p)if(phases[p].members.size()==1) {
            checkpoint();
            const auto i=offset[p-first];
            const double a=free->solid_difference[i];
            if(!a || (!initial_capacity && !(free->target/a>0)))continue;
            groups.push_back(p);
            components.push_back(i);
            try {
                const auto full=phase_balances(req,elements,{gases,{}},{solids,{}},components,{},
                                               PhaseBalanceMode::solve,pinned_feed);
                if(auto result=try_basis(full))return result;
            } catch(const std::runtime_error&) {
                // A failed partition for one oxide says nothing about
                // the other trial phases. Respect cancellation and time.
                checkpoint();
            }
            components.pop_back();
            groups.pop_back();
        }
        // A pure phase can be stable at the initial volume but unstable
        // at the requested pressure. Retry with no pure phase and apply
        // the same stability margin at the final volume.
        if(initial_capacity && !req.volume_m3)return try_basis(balances,true);
    } catch(const std::runtime_error&) {
        // Unavailable rank, a missing gas partition or roundoff at a
        // phase boundary cannot establish this particular solution.
        checkpoint();
    }
    return {};
}

template<class Kernel,class Phases>
std::optional<typename Kernel::KernelResult> closed_solution_pair(
        Kernel& kernel,Phases& phases,const Request& req,const std::vector<int>& elements,
        const std::vector<const Species*>& ordered,size_t gas_count,const std::vector<double>& feed,
        const FixedPhaseFeed* pinned_feed) {
    const size_t first=gas_count?1:0;
    if(elements.size()<5 || feed.size()<elements.size() || feed.size()-elements.size()>gas_count ||
       (req.volume_m3 && !first) ||
       phases.size()<first+2)return {};
    std::vector<size_t> groups,offset{0};
    size_t count=0;
    for(size_t p=first;p<phases.size();++p) {
        const auto size=phases[p].members.size();
        if(size>1) {
            groups.push_back(p);
            count+=size;
        }
        offset.push_back(offset.back()+size);
    }
    if(groups.size()!=2 || count>=elements.size() || offset.back()+gas_count!=ordered.size())return {};
    const auto attempt=[&](const std::vector<size_t>& active) {
        return try_solution_phases(kernel,phases,req,elements,ordered,gas_count,feed,pinned_feed,offset,active);
    };
    if(auto result=attempt(groups))return result;
    // At low pressure an alloy can evaporate completely. Its elements
    // are then balanced by the gas and possible pure condensates. Keep
    // the absent solution in every stability check.
    if(first)for(auto p:groups)
        if(auto result=attempt({p}))return result;
    return {};
}

} // namespace ethermo::detail
