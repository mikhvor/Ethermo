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
        const Request& req,const PairedPhase* free,const std::vector<double>& base,
        const std::vector<size_t>& offset,size_t first,unsigned& iterations) {
    constexpr double margin=2e-8;
    double lower=-INFINITY,upper=INFINITY;
    if(free)for(size_t p=first;p<phases.size();++p)if(phases[p].members.size()==1) {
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
    const double factor=req.volume_m3 ? std::log(standard_pressure)+std::log(*req.volume_m3)
        -std::log(gas_constant)-std::log(req.temperature_K) : 0.;
    double step=1;
    for(unsigned attempt=0;attempt<96;++attempt) {
        if(req.budget)req.budget->checkpoint();
        ++iterations;
        const double u=std::isfinite(lower) ?
            (std::isfinite(upper)?lower/2+upper/2:lower+step) :
            (std::isfinite(upper)?upper-step:0.);
        if(!(u>lower && u<upper))return {};
        PairPartition result{base,{}};
        if(free)for(size_t j=0;j<base.size();++j)
            result.potentials[j]+=u*free->direction[j];
        if(!first)return result;
        const auto gas=kernel.eval(phases.front(),result.potentials);
        if(!req.volume_m3 && gas.logz<phases.front().target-margin)return result;
        if(req.volume_m3) {
            result.logz=gas.logz;
            result.moles=std::exp(gas.logz+factor);
            if(!(result.moles>0) || !std::isnormal(result.moles))return {};
            for(double fraction:gas.x)result.gas.push_back(fraction*result.moles);
            if(!free)return result;
        }
        if(!free)return {};
        // Pressure is convex in u, also after charge equilibration.
        // Its derivative is proportional to the projected gas amount.
        // Form signed sums from the individual species so that the trace
        // does not disappear in a subtraction of two bulk balances.
        const auto& weights=req.volume_m3 ? result.gas : gas.x;
        double positive=std::max(0.,-free->target),negative=std::max(0.,free->target);
        for(size_t i=0;i<weights.size();++i) {
            const double term=free->difference[i]*weights[i];
            if(term>0)positive+=term;
            else negative-=term;
        }
        if(req.volume_m3 && std::abs(positive-negative)<=1e-12*std::max(positive,negative))
            return result;
        if(positive>negative)upper=u;
        else if(positive<negative)lower=u;
        else return {};
        step*=2;
    }
    return {};
}

// Two solutions can exhaust the feed exactly while leaving one element
// potential undetermined. A singular Newton matrix is then expected. The
// material balances fix each component once any vapor is subtracted.
// A pure condensate can also absorb an excess left by evaporation.
template<class Kernel,class Phases>
std::optional<typename Kernel::KernelResult> closed_solution_pair(
        Kernel& kernel,Phases& phases,const Request& req,const std::vector<int>& elements,
        const std::vector<const Species*>& ordered,size_t gas_count,const std::vector<double>& feed) {
    using Values=std::vector<double>;
    const size_t m=elements.size(),first=gas_count?1:0;
    if(m<5 || feed.size()!=m || (req.volume_m3 && !first) || phases.size()<first+2)return {};
    const auto checkpoint=[&](){if(req.budget)req.budget->checkpoint();};
    std::vector<size_t> groups,components,offset{0};
    for(size_t p=first;p<phases.size();++p) {
        const auto size=phases[p].members.size();
        if(size>1) {
            groups.push_back(p);
            for(size_t j=0;j<size;++j)components.push_back(offset.back()+j);
        }
        offset.push_back(offset.back()+size);
    }
    if(groups.size()!=2 || components.size()+1!=m || offset.back()+gas_count!=ordered.size())return {};
    Values inventory=feed;
    const double scale=*std::max_element(inventory.begin(),inventory.end());
    for(double& b:inventory) {
        b/=scale;
        if(!(b>1e-12))return {};
    }
    try {
        const std::vector<const Species*> solids(ordered.begin()+gas_count,ordered.end());
        const std::vector<const Species*> gases(ordered.begin(),ordered.begin()+gas_count);
        const auto try_basis=[&](const PhaseBalances& balances)->std::optional<typename Kernel::KernelResult> {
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
                if(req.volume_m3 && groups.size()==3 && *i==components.back())n[*i]=0;
                else if(!(n[*i]>0) || !std::isnormal(n[*i]))return {};
            }
            const auto* free=balances.vapor.empty() ? nullptr : &balances.vapor.front();
            unsigned iterations=0;
            // At a specified gas volume, pressures separated by one ulp
            // can imply entirely different amounts of vapor. Iterate the
            // solution activities with V held fixed, not the pressure.
            for(unsigned pass=0;pass<48;++pass) {
                Values base(m);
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
                auto state=pair_partition(kernel,phases,req,free,base,offset,first,iterations);
                if(!state)return {};
                if(req.volume_m3) {
                    bool settled=true;
                    for(size_t i:components) {
                        const auto& row=*rows[i];
                        double loss=0;
                        for(size_t k=0;k<gas_count;++k)loss+=row.difference[k]*state->gas[k];
                        // For a large vapor volume the initial saturation
                        // pressure can put more of a metal in the gas than
                        // is available. Use the current vapor/solid ratio
                        // for the next positive split of this balance.
                        const double stock=row.target/row.solid_difference[i];
                        const double evaporated=loss/row.solid_difference[i];
                        const double next=stock>0 && evaporated>0 && n[i]>0 ?
                            stock/(1+evaporated/n[i]) : stock-evaporated;
                        if(!(next>0) || !std::isnormal(next))return {};
                        if(std::abs(next-n[i])>2e-13*n[i])settled=false;
                        n[i]=next;
                    }
                    if(!settled)continue;
                    phases.front().target=state->logz;
                    total.front()=state->moles;
                }
                auto active=groups;
                if(req.volume_m3)active.push_back(0);
                auto& x=state->potentials;
                for(size_t p:active) {
                    const double normalized=total[p]/scale;
                    if(!std::isnormal(normalized))return {};
                    x.push_back(normalized);
                }
                const auto y=kernel.trial(phases,inventory,active,x);
                if(kernel.norm(y.residual)>1e-10)return {};
                for(size_t p=0;p<phases.size();++p)
                    if(!total[p] && !(y.phases[p].logz<phases[p].target-1e-8))return {};
                return kernel.finish(phases,inventory,active,x,y,scale,iterations);
            }
            return {};
        };
        const auto balances=phase_balances(req,elements,{gases,{}},{solids,{}},components,{});
        if(balances.vapor.size()!=1)return {};
        const auto& free=balances.vapor.front();
        if(req.volume_m3 || free.target==0) {
            if(auto result=try_basis(balances))return result;
            if(!req.volume_m3)return {};
        }
        // An excess as small as one ulp may require another pure phase.
        // Pivot on it too, so no small amount comes from subtracting two
        // rounded bulk amounts. Verify all competing phases as before.
        for(size_t p=first;p<phases.size();++p)if(phases[p].members.size()==1) {
            checkpoint();
            const auto i=offset[p-first];
            const double a=free.solid_difference[i];
            if(!a || (!req.volume_m3 && !(free.target/a>0)))continue;
            groups.push_back(p);
            components.push_back(i);
            const auto full=phase_balances(req,elements,{gases,{}},{solids,{}},components,{});
            if(auto result=try_basis(full))return result;
            components.pop_back();
            groups.pop_back();
        }
    } catch(const std::runtime_error&) {
        // Unavailable rank, a missing gas partition or roundoff at a
        // phase boundary cannot establish this particular solution.
        checkpoint();
    }
    return {};
}

} // namespace ethermo::detail
