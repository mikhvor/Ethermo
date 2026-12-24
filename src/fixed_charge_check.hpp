#pragma once

#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ethermo::detail {
// A pair of rounded zeros is not evidence of neutrality. Independently
// sum the signed groups from the individual log amounts. Both groups
// must be smaller than the normal range and balance to relative tolerance.
inline bool balanced_charge_traces(const std::vector<Amount>& amounts) {
    double pos=-std::numeric_limits<double>::infinity(),neg=pos;
    bool electron=false;
    for(const auto& a:amounts) {
        if(!a.charge)continue;
        if(!a.trace || a.condensed || a.moles!=0 || !std::isfinite(a.log_trace_moles))return false;
        if(a.name=="e-" && a.charge==-1)electron=true;
        const double q=a.log_trace_moles+std::log(std::abs(static_cast<double>(a.charge)));
        double& group=a.charge>0?pos:neg;
        const double hi=std::max(group,q),lo=std::min(group,q);
        group=hi+std::log1p(std::exp(lo-hi));
    }
    return electron && std::isfinite(pos) && std::isfinite(neg) &&
        std::max(pos,neg)<std::log(std::numeric_limits<double>::min()) && std::abs(pos-neg)<=1e-9;
}

// Match the TP solver's exact fixed-charge reduction before comparing free
// charge groups: large cancelling FIX values must not mask trace imbalance.
inline double exact_charge_sum(double a,double b) {
    const double sum=a+b;
    if(!std::isfinite(sum) || (sum!=0 && std::abs(sum)<std::numeric_limits<double>::min()))
        throw std::runtime_error("Fixed charge sum cannot be represented exactly");
    const double bv=sum-a;
    const double error=(a-(sum-bv))+(b-bv);
    if(!std::isfinite(error) || error!=0)throw std::runtime_error("Fixed charge sum cannot be represented exactly");
    return sum;
}
// A rounded intermediate sum can lose a bit which a later term
// restores. Keep all TwoSum residuals until the whole sign group is
// known, then require a single exactly representable normal amount.
class FixedChargeGroup {
    std::vector<double> terms;
    void append(double x) {
        size_t used=0;
        for(double term:terms) {
            const double sum=x+term;
            if(!std::isfinite(sum))throw std::runtime_error("Fixed charge sum cannot be represented exactly");
            const double bv=sum-x;
            const double low=(x-(sum-bv))+(term-bv);
            if(low!=0)terms[used++]=low;
            x=sum;
        }
        terms.resize(used);
        if(x!=0)terms.push_back(x);
    }
public:
    void add(double amount) {
        if(!(amount>=std::numeric_limits<double>::min()) || !std::isfinite(amount))
            throw std::runtime_error("Fixed charge amount cannot be represented exactly");
        append(amount);
    }
    double exact() const {
        if(terms.empty())return 0;
        if(terms.size()==1)return terms.front();
        double total=0;
        for(double term:terms)total+=term;
        auto residual=*this;
        residual.append(-total);
        if(!residual.terms.empty() || !(total>=std::numeric_limits<double>::min()))
            throw std::runtime_error("Fixed charge sum cannot be represented exactly");
        return total;
    }
};
inline void verify_remaining_charge(const std::vector<Amount>& amounts,
                                    const std::vector<std::pair<std::string,double>>& fixed) {
    const auto is_fixed=[&](const std::string& n){return std::any_of(fixed.begin(),fixed.end(),[&](const auto& f){return f.first==n;});};
    FixedChargeGroup fixed_positive,fixed_negative;
    for(const auto& a:amounts) if(a.charge && a.moles>0 && is_fixed(a.name)) {
        const double magnitude=std::abs(static_cast<double>(a.charge)),q=a.moles*magnitude;
        if(!std::isfinite(q) || q<std::numeric_limits<double>::min() || std::fma(a.moles,magnitude,-q)!=0)
            throw std::runtime_error("Fixed charge amount cannot be represented exactly");
        (a.charge>0?fixed_positive:fixed_negative).add(q);
    }
    const double fixed_positive_amount=fixed_positive.exact();
    const double net=exact_charge_sum(fixed_positive_amount,-fixed_negative.exact());
    const auto electron=std::find_if(amounts.begin(),amounts.end(),[](const Amount& a){
        return a.name=="e-" && a.charge==-1 && !a.condensed;
    });
    if(electron==amounts.end())throw std::runtime_error("Missing electron in ionized state");
    if(net==0 && fixed_positive_amount>0) {
        bool positive=false,negative=false,occupied=false;
        for(const auto& a:amounts)if(a.charge && !is_fixed(a.name)) {
            positive|=a.charge>0;
            negative|=a.charge<0;
            occupied|=a.moles!=0;
        }
        // A zero free electron is possible only if no free cation
        // remains. Opposite free carriers must still pass the trace check.
        if((!positive || !negative) && !occupied && (!is_fixed("e-") || electron->moles>0))return;
    }
    if(!(electron->moles>0))throw std::runtime_error("Missing positive electron amount in ionized state");
    double pos=net>0?std::log(net):-std::numeric_limits<double>::infinity();
    double neg=net<0?std::log(-net):-std::numeric_limits<double>::infinity();
    const auto add=[](double current,double value) {
        if(!std::isfinite(current))return value;
        const double hi=std::max(current,value),lo=std::min(current,value);
        return hi+std::log1p(std::exp(lo-hi));
    };
    for(const auto& a:amounts) if(a.charge && a.moles>0 && !is_fixed(a.name)) {
        const double logq=std::log(a.moles)+std::log(std::abs(static_cast<double>(a.charge)));
        double& group=a.charge>0?pos:neg;group=add(group,logq);
    }
    if(!std::isfinite(pos) || !std::isfinite(neg) || std::abs(pos-neg)>1e-9)
        throw std::runtime_error("Inner state residual charge failed relative verification");
}

inline void verify_ionized_charge(const Result& state,double pos,double neg,
                                  const std::vector<std::pair<std::string,double>>& fixed,
                                  bool allow_traces,const char* error) {
    if(allow_traces && fixed.empty() && pos==0 && neg==0 && state.charge_residual_mol==0 &&
       balanced_charge_traces(state.amounts))return;
    const double tolerance=1e-9*std::max(pos,neg);
    if(!(pos>0) || !(neg>0) || !std::isfinite(pos) || !std::isfinite(neg) ||
       !std::isfinite(state.charge_residual_mol) || std::abs(pos-neg)>tolerance ||
       std::abs(state.charge_residual_mol-(pos-neg))>tolerance)throw std::runtime_error(error);
    verify_remaining_charge(state.amounts,fixed);
}
}
