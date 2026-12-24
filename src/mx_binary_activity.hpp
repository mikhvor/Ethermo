#pragma once
#include "mx_saturation.hpp"
#include <array>
#include <optional>

namespace ethermo::detail {

// A competing pure phase C can have the composition a A + b B of the
// two MX members. In coexistence their chemical potentials require
// a log(x) + b log(1-x) = (gC - a gA - b gB)/(RT). On the branch
// x/(1-x) < a/b, C and B form an independent basis. Solve with those
// columns, then recover the split and verify all original activities.
inline std::optional<std::array<double,2>> compound_coefficients(
        const ElementVector& a,const ElementVector& b,const ElementVector& c) {
    for(size_t i=0;i<element_count;++i)if(a[i]>0)for(size_t j=0;j<element_count;++j) {
        const double det=a[i]*b[j]-a[j]*b[i];
        if(det==0)continue;
        const double p=(c[i]*b[j]-c[j]*b[i])/det,q=(a[i]*c[j]-a[j]*c[i])/det;
        if(!(p>0 && q>0) || std::floor(p)!=p || std::floor(q)!=q)return {};
        for(size_t e=0;e<element_count;++e)if(c[e]!=p*a[e]+q*b[e])return {};
        return std::array<double,2>{p,q};
    }
    return {};
}

template<class SolvePure>
std::optional<IdealTPResult> compound_coexistence(const IdealTPRequest& input,
        const IdealTPRequest& pure,const std::vector<Species>& original,
        const std::vector<const Species*>& ordered,const std::vector<int>& active,
        size_t first,size_t omit,size_t other,double a,double b,bool ionized,
        std::optional<double> volume,SolvePure solve_pure) {
    const size_t keep=first+(omit==first);
    const double t=input.temperature_K;
    const auto left=nasa_properties(original[omit],t),right=nasa_properties(original[keep],t);
    const auto compound=nasa_properties(original[other],t);
    const double target=compound.g_rt-a*left.g_rt-b*right.g_rt;
    const auto affinity=[&](double ratio){
        const double tail=std::log1p(std::exp(-std::abs(ratio)));
        return a*(std::min(0.,ratio)-tail)+b*(-std::max(0.,ratio)-tail)-target;
    };
    // Near the maximum a small error in the affinity can move the root
    // enough to change the sign of the recovered compound amount.
    const double margin=std::max(1e-10,128*std::numeric_limits<double>::epsilon()*
        (1+std::abs(compound.g_rt)+a*std::abs(left.g_rt)+b*std::abs(right.g_rt)));
    const double start=std::log(std::numeric_limits<double>::min()),peak=std::log(a/b);
    if(!(affinity(start)<-margin && affinity(peak)>margin))return {};
    const auto upper_ratio=[&](double level){
        double lo=start,hi=peak;
        for(int k=0;k<64;++k) {
            if(input.budget)input.budget->checkpoint();
            const double mid=(lo+hi)*.5;
            if(affinity(mid)>level)hi=mid;else lo=mid;
        }
        return std::exp(hi);
    };
    const double ratio=upper_ratio(0),upper=upper_ratio(margin),log_keep=-std::log1p(ratio);
    if(!(ratio>0 && upper>=ratio && 1-upper*b/a>1e-8))return {};
    auto reduced=pure;
    reduced.condensed_groups.erase(reduced.condensed_groups.begin()+(omit-pure.gas_species.size()));
    auto data=original;
    for(auto& range:data[keep].intervals)range.coefficients[8]-=log_keep;
    data.erase(data.begin()+omit);
    auto out=solve_pure(reduced,ionized,volume,data,true);
    auto& state=out.result;
    auto& n=state.amounts;
    n.insert(n.begin()+omit,Amount{original[omit].name,true,0});
    const double excess=n[keep].moles,bound=n[other].moles;
    if(!(excess>0 && bound>0 && bound-excess*upper/(a-upper*b)>1e-10*bound))return {};
    const double retained=excess/(1-ratio*b/a),restored=ratio*retained;
    const double remaining=bound-restored/a;
    if(!(remaining>1e-10*bound && restored>=std::numeric_limits<double>::min()))return {};

    // Replace the reduced amounts and their extensive contributions.
    // The gas and every other pure phase are unchanged.
    n[omit].moles=restored;
    n[keep].moles=retained;
    n[other].moles=remaining;
    const auto checked=binary_phase_residual(state,first,original,input.budget);
    if(!checked)return {};
    state.max_kkt_residual=std::max(*checked,state.max_kkt_residual);
    if(!(state.max_kkt_residual<=1e-9))return {};
    ElementVector totals{};
    double gas=0;
    std::vector<const Species*> present;
    out.phase_indices.clear();
    for(size_t i=0;i<n.size();++i) {
        if(input.budget)input.budget->checkpoint();
        if(n[i].name!=original[i].name || !std::isfinite(n[i].moles))return {};
        if(!n[i].condensed)gas+=n[i].moles;
        else if(i!=omit && n[i].moles>0)present.push_back(ordered[i]);
        for(int e:active)totals[e]+=n[i].moles*original[i].atoms[e];
        out.phase_indices.push_back(n[i].condensed ? i+1-pure.gas_species.size()-(i>first) : 0);
    }
    if(!(gas>0) || !independent_condensates(present,input.element_moles))return {};
    for(int e:active) {
        state.element_residuals_mol[e]=totals[e]-input.element_moles[e];
        if(!(std::abs(state.element_residuals_mol[e])<=1e-9*input.element_moles[e]))return {};
    }
    Request req{t,volume?0.:input.pressure_Pa,input.element_moles,{},ionized,volume};
    req.budget=input.budget;
    check_binary_traces(req,input,active,{},ordered,state,gas,needs_molecular_seed(input,original,ordered));
    const double extent=restored/a;
    auto& props=state.properties;
    props.enthalpy_J+=extent*(a*left.h_J_mol+b*right.h_J_mol-compound.h_J_mol);
    props.frozen_heat_capacity_J_per_K+=extent*(a*left.cp_J_mol_K+b*right.cp_J_mol_K-compound.cp_J_mol_K);
    props.entropy_J_per_K+=extent*(a*(left.s_J_mol_K-gas_constant*(std::log(ratio)+log_keep))+
        b*(right.s_J_mol_K-gas_constant*log_keep)-compound.s_J_mol_K);
    const double gibbs=props.enthalpy_J-t*props.entropy_J_per_K;
    if(!std::isfinite(gibbs) || !std::isfinite(props.frozen_heat_capacity_J_per_K) ||
       std::abs(gibbs-props.gibbs_energy_J)>1e-9*(1+std::abs(props.enthalpy_J)+std::abs(gibbs)))return {};
    props.gibbs_energy_J=gibbs;
    return out;
}

// At a specified ideal mole fraction x, the condensed member has
// g/(RT) = g0/(RT) + log(x). A pure-phase calculation with these two
// activities keeps the independent vapor balances even when the joint
// gas/solution Newton matrix is singular. Only a self-consistent pair of
// positive amounts can certify an active binary solution.
template<class SolvePure>
std::optional<IdealTPResult> binary_activity_retry(const IdealTPRequest& input,
        const std::vector<Species>& data,bool ionized,std::optional<double> volume,SolvePure solve_pure) {
    if(input.gas_species.empty())return {};
    auto pure=input;
    pure.condensed_groups.clear();
    std::vector<Species> trial;
    for(const auto& name:input.gas_species)trial.push_back(find_species(data,name));
    size_t first=0;
    for(const auto& group:input.condensed_groups) {
        if(input.budget)input.budget->checkpoint();
        if(group.size()==2 && !first)first=trial.size();
        else if(group.size()!=1)return {};
        for(const auto& name:group) {
            pure.condensed_groups.push_back({name});
            trial.push_back(find_species(data,name));
        }
    }
    if(!first || pure.condensed_groups.size()>199)return {};
    std::vector<const Species*> ordered;
    for(const auto& sp:trial)ordered.push_back(&sp);
    std::vector<int> active;
    for(size_t e=0;e<element_count;++e)if(input.element_moles[e]>0)active.push_back(static_cast<int>(e));
    if(active.size()<3 || !independent_condensates({ordered[first],ordered[first+1]},input.element_moles))return {};

    const double t=input.temperature_K;
    std::array<double,2> capacity{INFINITY,INFINITY};
    std::array<Properties,2> original;
    for(size_t i=0;i<2;++i) {
        const auto& member=trial[first+i];
        // The entropy shift below edits the ordinary intervals only. For
        // a single verified join keep this retry outside its transition.
        if(member.synthetic || (member.astra_transition_fits &&
           (member.astra_transition_fits->size()!=2 || astra_transition_active(member,t))) || !member.astra_point_fits.empty() ||
           std::count_if(member.atoms.begin(),member.atoms.end(),[](double v){return v>0;})<2)return {};
        original[i]=nasa_properties(member,t);
        for(int e:active)if(member.atoms[e]>0)
            capacity[i]=std::min(capacity[i],input.element_moles[e]/member.atoms[e]);
        if(!std::isfinite(capacity[i]) || !(capacity[i]>0))return {};
    }

    for(size_t other=input.gas_species.size();other<trial.size();++other) {
        if(input.budget)input.budget->checkpoint();
        if(other==first || other==first+1)continue;
        const auto weights=compound_coefficients(trial[first].atoms,trial[first+1].atoms,trial[other].atoms);
        if(!weights)continue;
        for(size_t side=0;side<2;++side) {
            try {
                auto split=compound_coexistence(input,pure,trial,ordered,active,first,first+side,other,
                    (*weights)[side],(*weights)[1-side],ionized,volume,solve_pure);
                if(split)return split;
            } catch(const std::runtime_error&) {
                // A failed reduced basis does not rule out the opposite branch.
            }
        }
    }

    double ratio=std::log(capacity[0])-std::log(capacity[1]);
    const double inventory_ratio=ratio;
    if(ionized) {
        // A neutral equilibrium can give an accurate first ratio in a
        // cold mixture. Discard its state and solve again with every ion
        // and the electron before accepting anything.
        auto neutral=input;
        auto& gas=neutral.gas_species;
        gas.erase(std::remove_if(gas.begin(),gas.end(),[&](const auto& name){
            if(input.budget)input.budget->checkpoint();
            return find_species(data,name).charge!=0;
        }),gas.end());
        try {
            if(auto start=binary_activity_retry(neutral,data,false,volume,solve_pure)) {
                const auto offset=first-(input.gas_species.size()-gas.size());
                const auto& amounts=start->result.amounts;
                const double left=amounts.at(offset).moles,right=amounts.at(offset+1).moles;
                if(left>0 && right>0)ratio=std::log(left)-std::log(right);
            }
        } catch(const std::runtime_error&) {
            // The inventory estimate remains valid without a neutral start.
        }
    }
    double lo=-INFINITY,hi=INFINITY,previous=0,previous_error=0;
    unsigned iterations=0;
    for(unsigned attempt=0;attempt<32 && iterations<12000;++attempt) {
        if(input.budget)input.budget->checkpoint();
        const double tail=std::log1p(std::exp(-std::abs(ratio)));
        const double log_x[]={std::min(0.,ratio)-tail,-std::max(0.,ratio)-tail};
        // Shift only the entropy constant of the two private copies.
        // This includes mixing once, without changing enthalpy or Cp.
        for(size_t i=0;i<2;++i) {
            auto& sp=trial[first+i];
            const auto& source=find_species(data,sp.name);
            for(size_t j=0;j<sp.intervals.size();++j)
                sp.intervals[j].coefficients[8]=source.intervals[j].coefficients[8]-log_x[i];
        }
        const bool neutral_start=attempt==0 && ratio!=inventory_ratio;
        IdealTPResult out;
        try {
            out=solve_pure(pure,ionized,volume,trial,true);
        } catch(const std::runtime_error&) {
            if(!neutral_start)throw;
            ratio=inventory_ratio;
            continue;
        }
        auto& state=out.result;
        iterations+=state.iterations;
        const double left=state.amounts.at(first).moles,right=state.amounts.at(first+1).moles;
        if(neutral_start && (!(left>0 && right>0) ||
           std::abs(std::log(left)-std::log(right)-ratio)>=2e-13)) {
            ratio=inventory_ratio;
            continue;
        }
        if(left==0 && right==0) {
            double gas=0;
            for(const auto& item:state.amounts)if(!item.condensed)gas+=item.moles;
            Request req{t,volume?0.:input.pressure_Pa,input.element_moles,{},ionized,volume};
            req.budget=input.budget;
            if(active.size()==3)verify_solution_traces(req,active,ordered,state);
            else check_binary_traces(req,input,active,{},ordered,state,gas,needs_molecular_seed(input,data,ordered));
            const auto checked=binary_phase_residual(state,first,data,input.budget,true);
            if(!checked)return {};
            state.max_kkt_residual=std::max(*checked,state.max_kkt_residual);
            if(!(state.max_kkt_residual<=1e-9))return {};
            for(size_t j=first+1;j<out.phase_indices.size();++j)--out.phase_indices[j];
            state.iterations=iterations;
            return out;
        }
        if(left==0 || right==0) {
            if(left==0)hi=ratio;else lo=ratio;
            ratio=std::isfinite(lo) && std::isfinite(hi) ? (lo+hi)*.5 : ratio+(left==0?-2.:2.);
            previous_error=0;
            continue;
        }
        const double residual=std::log(left)-std::log(right)-ratio;
        if(!std::isfinite(residual))return {};
        if(std::abs(residual)<2e-13) {
            std::vector<const Species*> present;
            double gas=0;
            for(size_t j=0;j<state.amounts.size();++j) {
                const auto& amount=state.amounts[j];
                if(!amount.condensed)gas+=amount.moles;
                else if(amount.moles>0)present.push_back(ordered[j]);
            }
            if(!(gas>0) || !independent_condensates(present,input.element_moles))return {};
            // Recheck the chemical-potential shift using the reported
            // fractions and the unmodified properties of each member.
            double shift_error=0;
            for(size_t i=0;i<2;++i) {
                const auto p=nasa_properties(trial[first+i],t);
                const double x=state.amounts[first+i].moles/(left+right);
                if(!(x>=std::numeric_limits<double>::min()))return {};
                const double delta=p.g_rt-original[i].g_rt-std::log(x);
                if(!std::isfinite(delta) || std::abs(delta)>1e-11)return {};
                shift_error=std::max(shift_error,std::abs(delta));
            }
            const auto checked=binary_phase_residual(state,first,data,input.budget);
            if(!checked)return {};
            state.max_kkt_residual=std::max(*checked,state.max_kkt_residual+shift_error);
            if(!(state.max_kkt_residual<=1e-9))return {};
            Request req{t,volume?0.:input.pressure_Pa,input.element_moles,{},ionized,volume};
            req.budget=input.budget;
            check_binary_traces(req,input,active,{},ordered,state,gas,needs_molecular_seed(input,data,ordered));
            for(size_t j=first+1;j<out.phase_indices.size();++j)--out.phase_indices[j];
            state.iterations=iterations;
            return out;
        }
        if(residual>0)lo=ratio;else hi=ratio;
        double step=residual;
        if(previous_error!=0 && previous_error!=residual) {
            const double secant=residual*(ratio-previous)/(previous_error-residual);
            if(secant*residual>0 && std::abs(secant)<std::abs(step))step=secant;
        }
        previous=ratio;
        previous_error=residual;
        ratio+=step;
        if(!(lo<ratio && ratio<hi)) {
            if(!std::isfinite(lo) || !std::isfinite(hi))return {};
            ratio=(lo+hi)*.5;
        }
    }
    return {};
}
} // namespace ethermo::detail
