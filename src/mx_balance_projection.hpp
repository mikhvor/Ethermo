#pragma once
#include "phase_balances.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace ethermo::detail {

// An ideal solution constrains the sum of its activities, not each
// constituent amount. Project on the stoichiometry of the individual
// species so that, for example, K+Na-Cl-F cancels every neutral salt
// *before* a tiny vapor excess is added to the balance or Jacobian.
struct MXBalanceProjection {
    const Request& request;
    const std::vector<int>& elements;
    const std::vector<const Species*>& ordered;
    const FixedPhaseFeed* pinned_feed{};
    size_t fixed_gases{};

    using Values=std::vector<double>;

    // Replace only the material rows of an active-set Newton trial. Keep
    // all normalization and phase-stability equations of the original model.
    template<class Trial>
    void apply(Trial& trial,const std::vector<size_t>& active,const Values& x,double scale,
               std::optional<PhaseBalances>& cached) const {
        const size_t m=elements.size()+fixed_gases;
        const auto& phases=trial.phases;
        const size_t gas_count=phases.front().x.size();
        if(fixed_gases>gas_count || x.size()!=m+active.size())
            throw TPNumericalError("Invalid projected MX coordinates");
        const size_t free_gas=gas_count-fixed_gases;
        // A pinned gas participates in the charge equation but has
        // its own amount coordinate instead of physical atom counts.
        const auto coefficient=[&](size_t i,size_t j) {
            if(i>=free_gas && i<gas_count)return j==elements.size()+i-free_gas ? 1. : 0.;
            return j<elements.size() ? ordered[i]->atoms[elements[j]] : 0.;
        };
        std::vector<size_t> position(phases.size(),active.size());
        for(size_t k=0;k<active.size();++k)position[active[k]]=k;
        Values weights;
        weights.reserve(ordered.size());
        for(size_t i=0;i<phases.size();++i) {
            const double n=position[i]<active.size() ? x[m+position[i]] : 0.;
            for(double fraction:phases[i].x)weights.push_back(n*fraction);
        }
        if(weights.size()!=ordered.size())throw TPNumericalError("Invalid projected MX dimensions");
        // Keep the basis fixed during a line search. Reordering it on a
        // small trial step would compare residuals of different equations.
        if(!cached && fixed_gases) {
            auto mobile=ordered;
            auto amounts=weights;
            mobile.erase(mobile.begin()+free_gas,mobile.begin()+gas_count);
            amounts.erase(amounts.begin()+free_gas,amounts.begin()+gas_count);
            cached=phase_balances(request,elements,{mobile,{}},{{},{}},{},amounts,PhaseBalanceMode::solve,pinned_feed);
            for(auto& row:cached->vapor)row.difference.insert(row.difference.begin()+free_gas,fixed_gases,0.);
        }
        if(!cached)cached=phase_balances(request,elements,{ordered,{}},{{},{}},{},weights,PhaseBalanceMode::solve,pinned_feed);
        const auto& basis=*cached;
        // d(phi)/d(lambda) follows from the neutral gas equation sum(z*x)=0.
        // Scale by the largest charged fraction before taking either moment.
        Values charge_slope(m);
        if(request.ionized) {
            const auto& gas=phases.front();
            double largest=0,second=0;
            for(size_t i=0;i<gas.x.size();++i)if(ordered[i]->charge)largest=std::max(largest,gas.x[i]);
            if(!(largest>0))throw TPNumericalError("No charged gas for projected MX balance");
            for(size_t i=0;i<gas.x.size();++i)if(const double z=ordered[i]->charge) {
                const double w=z*(gas.x[i]/largest);
                second+=w*z;
                for(size_t j=0;j<m;++j)charge_slope[j]-=w*coefficient(i,j);
            }
            for(auto& d:charge_slope)d/=second;
        }
        for(const auto& row:basis.vapor) {
            if(request.budget)request.budget->checkpoint();
            auto& gradient=trial.jac[row.row];
            std::fill(gradient.begin(),gradient.end(),0.);
            const double target=row.target/scale;
            double positive=std::max(0.,-target),negative=std::max(0.,target);
            for(size_t j=0;j<weights.size();++j) {
                const double term=row.difference[j]*weights[j];
                if(term>0)positive+=term;
                else negative-=term;
            }
            if(!(positive>=std::numeric_limits<double>::min() && negative>=std::numeric_limits<double>::min()) ||
               !std::isfinite(positive) || !std::isfinite(negative))
                throw TPSingularError("singular projected MX balance");
            // The ratio may start many orders of magnitude away from 1.
            // A relative difference would saturate and lose the line search.
            trial.residual[row.row]=std::log(positive)-std::log(negative);
            size_t index=0;
            for(size_t i=0;i<phases.size();++i) {
                const auto& phase=phases[i];
                const size_t k=position[i];
                for(double fraction:phase.x) {
                    const auto a=index++;
                    const double d=row.difference[a];
                    if(k==active.size() || d==0)continue;
                    const double term=d*weights[a];
                    const double divisor=d>0 ? positive : negative;
                    gradient[m+k]+=d*fraction/divisor;
                    for(size_t j=0;j<m;++j)
                        gradient[j]+=(term/divisor)*(coefficient(a,j)-phase.mean[j]+
                                                      ordered[a]->charge*charge_slope[j]);
                }
            }
        }
    }

    // Rebuild an independent basis on the actual, unscaled output, now
    // including the charge row. An isolated column contributes to one
    // projected balance only. Bounding each residual by such a term also
    // bounds every linear combination, by the triangle inequality.
    void verify(const Values& amounts) const {
        if(amounts.size()!=ordered.size())throw TPNumericalError("Invalid projected MX result");
        const auto basis=phase_balances(request,elements,{ordered,{}},{{},{}},{},amounts,PhaseBalanceMode::verify,pinned_feed);
        std::vector<size_t> nonzero(ordered.size());
        for(const auto& row:basis.vapor)
            for(size_t j=0;j<ordered.size();++j)if(row.difference[j])++nonzero[j];
        for(const auto& row:basis.vapor) {
            if(request.budget)request.budget->checkpoint();
            double positive=std::max(0.,-row.target),negative=std::max(0.,row.target),anchor=0.;
            for(size_t j=0;j<ordered.size();++j)if(row.difference[j]) {
                const double term=row.difference[j]*amounts[j];
                if(term>0)positive+=term;
                else negative-=term;
                if(nonzero[j]==1)anchor=std::max(anchor,std::abs(term));
            }
            // A gas-free solution can satisfy an exact stoichiometric
            // relation (or a zero charge row) with no carriers at all.
            // Nonzero terms on only one side must still fail.
            if(positive==0 && negative==0)continue;
            const double rounding=(amounts.size()+3)*std::numeric_limits<double>::epsilon()*(positive+negative);
            if(!(anchor>0 && std::isfinite(anchor) &&
                 std::abs(positive-negative)+rounding<=1e-8*anchor))
                throw TPNumericalError("Unverified projected MX trace balance");
        }
    }
};

} // namespace ethermo::detail
