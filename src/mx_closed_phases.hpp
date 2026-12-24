#pragma once
#include "phase_balances.hpp"
#include <algorithm>
#include <cmath>
#include <optional>

namespace ethermo::detail {

// Two solutions can exhaust the feed exactly while leaving one element
// potential undetermined. A singular Newton matrix is then expected. The
// material balances fix every component amount. The remaining potential
// must make all other phases strictly unstable, including the whole gas.
template<class Kernel,class Phases>
std::optional<typename Kernel::KernelResult> closed_solution_pair(
        Kernel& kernel,const Phases& phases,const Request& req,const std::vector<int>& elements,
        const std::vector<const Species*>& ordered,size_t gas_count,const std::vector<double>& feed) {
    using Values=std::vector<double>;
    const size_t m=elements.size(),first=gas_count?1:0;
    if(m<5 || feed.size()!=m || req.volume_m3 || phases.size()<first+2)return {};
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
                if(!(n[*i]>0) || !std::isnormal(n[*i]))return {};
            }
            Values base(m);
            for(const auto p:groups) {
                const size_t start=offset[p-first],end=offset[p-first+1];
                for(size_t i=start;i<end;++i)total[p]+=n[i];
                for(size_t i=start;i<end;++i) {
                    if(!rows[i])return {};
                    const double mu=phases[p].members[i-start].g+std::log(n[i]/total[p]);
                    for(size_t j=0;j<m;++j)base[j]+=mu*rows[i]->direction[j]/rows[i]->solid_difference[i];
                }
            }
            const auto finish=[&](Values x,unsigned iteration)->std::optional<typename Kernel::KernelResult> {
                for(size_t p:groups)x.push_back(total[p]/scale);
                const auto y=kernel.trial(phases,inventory,groups,x);
                if(kernel.norm(y.residual)>1e-10)return {};
                for(size_t p=0;p<phases.size();++p)
                    if(!total[p] && !(y.phases[p].logz<phases[p].target-1e-8))return {};
                return kernel.finish(phases,inventory,groups,x,y,scale,iteration);
            };
            if(balances.vapor.empty())return finish(base,1);
            const auto& free=balances.vapor.front();
            // Each inactive pure phase contributes a linear inequality in u.
            constexpr double margin=2e-8;
            double lower=-INFINITY,upper=INFINITY;
            for(size_t p=first;p<phases.size();++p)if(phases[p].members.size()==1) {
                checkpoint();
                const auto& member=phases[p].members.front();
                double gap=member.g-margin;
                for(size_t j=0;j<m;++j)gap-=member.a[j]*base[j];
                const double slope=free.solid_difference[offset[p-first]];
                if(slope>0)upper=std::min(upper,gap/slope);
                else if(slope<0)lower=std::max(lower,gap/slope);
                else if(!(gap>0))return {};
            }
            if(!(lower<upper))return {};
            const auto potentials=[&](double u){
                Values lambda=base;
                for(size_t j=0;j<m;++j)lambda[j]+=u*free.direction[j];
                return lambda;
            };
            // The log partition is convex, including after charge equilibration.
            // Its directional derivative is the mean gas stoichiometry along
            // the free direction. Find any strict witness inside the interval.
            double step=1;
            for(unsigned iteration=1;iteration<=96;++iteration) {
                checkpoint();
                const double u=std::isfinite(lower) ?
                    (std::isfinite(upper)?lower/2+upper/2:lower+step) :
                    (std::isfinite(upper)?upper-step:0.);
                if(!(u>lower && u<upper))return {};
                auto x=potentials(u);
                if(gas_count) {
                    const auto gas=kernel.eval(phases.front(),x);
                    if(gas.logz>=phases.front().target-margin) {
                        double slope=0;
                        for(size_t j=0;j<m;++j)slope+=free.direction[j]*gas.mean[j];
                        if(slope>0)upper=u;
                        else if(slope<0)lower=u;
                        else return {};
                        step*=2;
                        continue;
                    }
                }
                return finish(std::move(x),iteration);
            }
            return {};
        };
        const auto balances=phase_balances(req,elements,{{},{}},{solids,{}},components,{});
        if(balances.vapor.size()!=1)return {};
        const auto& free=balances.vapor.front();
        if(free.target==0)return try_basis(balances);
        // An excess as small as one ulp may require another pure phase.
        // Pivot on it too, so no small amount comes from subtracting two
        // rounded bulk amounts. Verify all competing phases as before.
        for(size_t p=first;p<phases.size();++p)if(phases[p].members.size()==1) {
            checkpoint();
            const auto i=offset[p-first];
            const double a=free.solid_difference[i];
            if(!a || !(free.target/a>0))continue;
            groups.push_back(p);
            components.push_back(i);
            const auto full=phase_balances(req,elements,{{},{}},{solids,{}},components,{});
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
