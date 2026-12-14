#pragma once
#include "thermo.hpp"
#include <cmath>
#include <initializer_list>
#include <limits>
#include <utility>
#include <vector>

namespace ethermo::detail {
// Exact expansion of the determinant b.(anchor x species). TwoProduct/FMA
// retains each low part, and TwoSum keeps cancellations instead of inventing
// a rounded sign, including for non-integral user stoichiometries.
template<class Row>
double exact_centered_determinant(const Row& b,const Row& anchor,const Row& species,
                                  std::initializer_list<Row> corrections={}) {
    using Vector=std::vector<double>;
    Vector expansion;
    const auto add=[&](double value) {
        Vector next;
        for(double term:expansion) {
            const double sum=value+term;
            if(!std::isfinite(sum))throw TPNumericalError("Centered determinant overflow");
            const double virtual_term=sum-value;
            const double error=(value-(sum-virtual_term))+(term-virtual_term);
            if(error!=0 && std::abs(error)<std::numeric_limits<double>::min())throw TPNumericalError("Centered determinant underflow");
            if(error!=0)next.push_back(error);
            value=sum;
        }
        if(value!=0)next.push_back(value);
        expansion=std::move(next);
    };
    const double safe_product=std::numeric_limits<double>::min()/std::numeric_limits<double>::epsilon()/std::numeric_limits<double>::epsilon();
    const auto product=[&](double x,double y) {
        const double p=x*y;
        if(!std::isfinite(p) || (x!=0 && y!=0 && std::abs(p)<safe_product))
            throw TPNumericalError("Centered determinant product is unrepresentable");
        const double error=std::fma(x,y,-p);
        if(error!=0 && std::abs(error)<std::numeric_limits<double>::min())throw TPNumericalError("Centered determinant underflow");
        return std::pair<double,double>{p,error};
    };
    const auto triple=[&](double x,double y,double z,double sign) {
        if(x==0 || y==0 || z==0)return;
        const auto first=product(x,y),high=product(first.first,z),low=product(first.second,z);
        add(sign*high.first);if(high.second!=0)add(sign*high.second);
        if(low.first!=0)add(sign*low.first);if(low.second!=0)add(sign*low.second);
    };
    // When b is itself a projection, accumulate its low parts in the
    // same expansion. Rounding each determinant separately can lose a trace.
    const auto accumulate=[&](const Row& row) {
        for(size_t i=0;i<3;++i) {
            const size_t j=(i+1)%3,k=(i+2)%3;
            triple(anchor[j],species[k],row[i],1);triple(anchor[k],species[j],row[i],-1);
        }
    };
    accumulate(b);
    for(const auto& correction:corrections)accumulate(correction);
    if(expansion.empty())return 0;
    double result=0;for(double value:expansion)result+=value;
    if(!std::isfinite(result) || std::abs(result)<std::numeric_limits<double>::min() || std::signbit(result)!=std::signbit(expansion.back()))
        throw TPNumericalError("Centered determinant is unrepresentable");
    return result;
}
} // namespace ethermo::detail
