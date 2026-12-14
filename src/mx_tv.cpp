#include "mx_tv.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ethermo {
static IdealTPResult solve_volume(const IdealTVRequest& r,const std::vector<Species>& data,bool ionized) {
    const auto checkpoint=[&](){if(r.budget)r.budget->checkpoint();};checkpoint();
    if(!std::isfinite(r.temperature_K)||r.temperature_K<=0||!std::isfinite(r.volume_m3)||r.volume_m3<=0||r.gas_species.empty())
        throw std::invalid_argument("Ideal V,T requires positive temperature and gas volume, and gas candidates");
    IdealTPRequest q;q.temperature_K=r.temperature_K;q.element_moles=r.element_moles;
    q.gas_species=r.gas_species;q.condensed_groups=r.condensed_groups;q.budget=r.budget;
    struct Probe {double logp, residual;IdealTPResult state;};
    const double minlog=std::log(std::numeric_limits<double>::min()),maxlog=std::log(std::numeric_limits<double>::max());
    auto probe=[&](double logp) {
        checkpoint();if(!std::isfinite(logp)||logp<minlog||logp>maxlog)throw TPNumericalError("Ideal V,T pressure is not representable");
        q.pressure_Pa=std::exp(logp);if(!std::isfinite(q.pressure_Pa)||q.pressure_Pa<std::numeric_limits<double>::min())throw TPNumericalError("Ideal V,T pressure is not representable");
        auto value=ionized ? solve_ion_ideal_tp(q,data) : solve_ideal_tp(q,data);
        checkpoint();
        const double volume=value.result.properties.ideal_gas_volume_m3;
        if(!std::isfinite(volume)||volume<0)throw TPNumericalError("Ideal V,T gas volume is invalid");
        return Probe{logp,volume==0?-std::numeric_limits<double>::infinity():std::log(volume)-std::log(r.volume_m3),std::move(value)};
    };
    auto first=probe(std::log(standard_pressure));
    constexpr double tolerance=1e-10, step=.69314718055994530942;
    auto finish=[&](Probe p) {
        checkpoint();double gas=0;for(size_t i=0;i<p.state.result.amounts.size();++i)if(p.state.phase_indices[i]==0)gas+=p.state.result.amounts[i].moles;
        if(!std::isfinite(gas)||gas<=0||!std::isfinite(p.residual)||std::abs(p.residual)>tolerance)
            throw TPNumericalError("Ideal V,T gas volume balance failed");
        const double eos=std::log(gas)+std::log(gas_constant)+std::log(r.temperature_K)-std::log(r.volume_m3);
        if(!std::isfinite(eos)||std::abs(eos-p.logp)>tolerance)throw TPNumericalError("Ideal V,T equation of state failed");
        return std::move(p.state);
    };
    if(std::abs(first.residual)<=tolerance)return finish(std::move(first));
    Probe lo=first,hi=first;bool bracketed=false;
    for(unsigned i=1;i<=128;++i){checkpoint();
        if(first.residual>0){hi=probe(first.logp+i*step);if(hi.residual<=0){bracketed=true;break;}}
        else {lo=probe(first.logp-i*step);if(lo.residual>=0){bracketed=true;break;}}
    }
    if(!bracketed)throw TPNumericalError("Ideal V,T pressure root not bracketed");
    for(unsigned i=0;i<200;++i){checkpoint();double mid=lo.logp+(hi.logp-lo.logp)/2;
        if(mid==lo.logp||mid==hi.logp)throw TPNumericalError("Ideal V,T pressure bracket exhausted");
        auto p=probe(mid);
        if(std::abs(p.residual)<=tolerance)return finish(std::move(p));
        if(p.residual>0)lo=std::move(p);else hi=std::move(p);
    }
    throw TPNumericalError("Ideal V,T pressure iteration limit");
}
IdealTPResult solve_ideal_tv(const IdealTVRequest& r,const std::vector<Species>& data) {
    return solve_volume(r,data,false);
}
IdealTPResult detail::solve_ion_pure_tv(const IdealTVRequest& r,const std::vector<Species>& data) {
    for(const auto& group:r.condensed_groups) {
        if(r.budget)r.budget->checkpoint();
        if(group.size()!=1)throw std::invalid_argument("Ionized V,T requires pure condensed phases");
    }
    return solve_volume(r,data,true);
}
}
