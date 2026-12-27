#include "ps.hpp"
#include "entropy_balance.hpp"
#include "fixed_charge_check.hpp"
#include "trace_probes.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
void check(const CalculationBudget* b) { if(b)b->checkpoint(); }
constexpr double tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
void ranges(const Species& s,double lo,double hi) {
    if(s.synthetic)throw std::runtime_error("P,S requires NASA9 data");
    auto v=s.intervals;
    for(const auto& a:v) {
        if(!std::isfinite(a.minimum_K)||!std::isfinite(a.maximum_K)||a.minimum_K<=0||a.maximum_K<=a.minimum_K||
           std::any_of(a.coefficients.begin(),a.coefficients.end(),[](double x){return !std::isfinite(x);}))
            throw std::runtime_error("Invalid P,S NASA interval: "+s.name);
    }
    std::sort(v.begin(),v.end(),[](const auto& a,const auto& b){return a.minimum_K<b.minimum_K;});
    double covered=lo;
    for(size_t i=0;i<v.size();++i) {
        const auto& a=v[i];
        if(i && a.minimum_K<v[i-1].maximum_K && a.minimum_K<=hi && v[i-1].maximum_K>=lo)
            throw std::runtime_error("P,S bracket overlaps NASA intervals: "+s.name);
        if(i && a.minimum_K==v[i-1].maximum_K && crosses_thermo_boundary(s,a.minimum_K,lo,hi)) {
            // A private condensed fit may be selected at the join alone.
            // Compare that value against the polynomial on each sampled
            // side without applying the point override to the side itself.
            const double t=a.minimum_K;
            const auto p=nasa_properties(s,t);
            const auto verify_side=[&](const Interval& range) {
                Species side{};
                side.name=s.name;
                side.intervals={range};
                const auto q=nasa_properties(side,t);
                const double scale=std::max({gas_constant,std::abs(p.s_J_mol_K),std::abs(q.s_J_mol_K)});
                const double hscale=std::max({gas_constant*t,std::abs(p.h_J_mol),std::abs(q.h_J_mol)});
                const bool jump_s=!std::isfinite(scale)||std::abs(p.s_J_mol_K-q.s_J_mol_K)>tolerance*scale;
                const bool jump_h=!std::isfinite(hscale)||std::abs(p.h_J_mol-q.h_J_mol)>tolerance*hscale;
                if(jump_h || jump_s)throw PSFitDiscontinuity(s.name,t,jump_h,jump_s);
            };
            if(lo<t)verify_side(v[i-1]);
            if(hi>t)verify_side(a);
        }
        if(covered>=hi || a.maximum_K<covered)continue;
        if(a.minimum_K>covered)throw std::runtime_error("P,S bracket crosses missing data: "+s.name);
        covered=std::max(covered,a.maximum_K);
    }
    if(covered<hi)throw std::runtime_error("P,S bracket outside data range: "+s.name);
}
struct Probe {Result result;double scale;};
}
void validate_ps_species_intervals(const Species& s,double lo,double hi) {
    if(!std::isfinite(lo)||!std::isfinite(hi)||lo<=0||hi<lo)throw std::runtime_error("Invalid P,S NASA interval bounds");
    ranges(s,lo,hi);
}
static PSResult solve_ps_impl(const PSRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& evaluator,
                              unsigned max_iterations,InverseDomain domain) {
    const bool node=domain==InverseDomain::table_node;
    check(r.budget);
    if(!std::isfinite(r.pressure_Pa)||r.pressure_Pa<=0||!std::isfinite(r.entropy_J_per_K)||
       !std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||(node?r.maximum_K!=r.minimum_K:r.maximum_K<=r.minimum_K)||!evaluator)
        throw std::runtime_error("Invalid P,S input");
    std::set<std::string> names;
    for(const auto& n:r.candidates) {check(r.budget);if(!names.insert(n).second)throw std::runtime_error("Duplicate P,S candidate: "+n);ranges(find_species(data,n),r.minimum_K,r.maximum_K);}
    std::set<std::string> fixed;
    ElementVector used{};
    for(const auto& f:r.fixed_species) {
        check(r.budget);
        if(!fixed.insert(f.first).second)throw std::runtime_error("Duplicate P,S fixed species: "+f.first);
        const auto& species=find_species(data,f.first);
        if(!names.count(f.first))ranges(species,r.minimum_K,r.maximum_K);
        for(size_t i=0;i<element_count;++i)used[i]+=f.second*species.atoms[i];
    }
    if(names.empty() && (fixed.empty() || used!=r.element_moles))
        throw std::runtime_error("P,S requires candidates for remaining elements");
    ElementVector remaining=r.element_moles;
    for(size_t i=0;i<element_count;++i)remaining[i]-=used[i];
    bool condensed_probe=false;
    detail::TraceProbes traces;
    auto probe=[&](double t) {
        check(r.budget);
        auto value=[&]() -> Result {
            try {auto v=evaluator(t);check(r.budget);return v;}
            catch(const CalculationCancelled&) {throw;}
            catch(...) {check(r.budget);throw;}
        }();
        if(r.allow_negligible_traces)traces.observe(value);
        if(value.temperature_K!=t||value.pressure_Pa!=r.pressure_Pa||value.ionized!=r.ionized||!std::isfinite(value.max_kkt_residual)||value.max_kkt_residual<0||value.max_kkt_residual>1e-8)
            throw std::runtime_error("Invalid P,S inner equilibrium state");
        double gas=0;std::set<std::string> seen;ElementVector atoms{};double pos=0,neg=0;
        for(const auto& a:value.amounts) {
            check(r.budget);const auto& s=find_species(data,a.name);
            if(!seen.insert(a.name).second||(!names.count(a.name)&&!fixed.count(a.name))||s.condensed!=a.condensed||s.charge!=a.charge||!std::isfinite(a.moles)||a.moles<0)
                throw std::runtime_error("Invalid P,S inner species state");
            if(a.condensed && a.moles>0 && !r.allow_condensed)
                throw std::runtime_error("P,S does not support positive condensed phases or phase coexistence");
            if(!a.condensed)gas+=a.moles;for(size_t i=0;i<element_count;++i)atoms[i]+=a.moles*s.atoms[i];
            double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
        }
        const bool pure=gas==0 && r.allow_condensed && r.fixed_species.empty() &&
                        detail::fully_condensed(value,r.element_moles,
                            [&](const std::string& n)->const Species& {return find_species(data,n);});
        if(!std::isfinite(gas) || (gas<=0 && !pure))throw std::runtime_error("Invalid P,S gas amount");
        for(size_t i=0;i<element_count;++i)if(!std::isfinite(atoms[i])||!std::isfinite(r.element_moles[i])||r.element_moles[i]<0||std::abs(atoms[i]-r.element_moles[i])>1e-9*std::max(r.element_moles[i],1e-12))throw std::runtime_error("P,S element balance failed");
        for(const auto& f:r.fixed_species) {const auto it=std::find_if(value.amounts.begin(),value.amounts.end(),[&](const Amount& a){return a.name==f.first;});if(it==value.amounts.end()||it->moles!=f.second)throw std::runtime_error("P,S fixed amount failed");}
        for(const auto& name:r.candidates) {const auto& species=find_species(data,name);bool active=true;for(size_t i=0;i<element_count;++i)if(species.atoms[i]>0 && remaining[i]<=0)active=false;if((active||fixed.count(name))&&!seen.count(name))throw std::runtime_error("P,S inner equilibrium omitted candidate: "+name);}
        if(r.ionized && !pure) {
            detail::verify_ionized_charge(value,pos,neg,r.fixed_species,r.allow_negligible_traces,
                                          "P,S charge balance failed");
        } else if(pos!=0||neg!=0)throw std::runtime_error("P,S unexpected charge");
        const double volume=gas*gas_constant*t/r.pressure_Pa;
        if(!std::isfinite(volume)||(!pure && volume<=0)||!std::isfinite(value.properties.ideal_gas_volume_m3)||std::abs(value.properties.ideal_gas_volume_m3-volume)>1e-9*volume)throw std::runtime_error("P,S ideal gas volume verification failed");
        const auto balance=detail::entropy_balance(value,gas,[&](const std::string& n)->const Species& {
            check(r.budget);return find_species(data,n);
        });
        const double entropy=balance.total,absolute=balance.absolute;
        condensed_probe|=balance.condensed;
        double atom_sum=0;for(double a:r.element_moles)atom_sum+=a;
        const double scale=std::max({std::abs(r.entropy_J_per_K),absolute,gas_constant*atom_sum});
        if(!std::isfinite(entropy)||!std::isfinite(scale)||scale<=0||!std::isfinite(value.properties.entropy_J_per_K)||std::abs(entropy-value.properties.entropy_J_per_K)>1e-9*scale)
            throw std::runtime_error("P,S inner entropy verification failed");
        return Probe{std::move(value),scale};
    };
    double lo=r.minimum_K,hi=r.maximum_K;auto a=probe(lo);
    double fa=a.result.properties.entropy_J_per_K-r.entropy_J_per_K;
    auto finish=[&](Probe p,unsigned iterations) {
        const double t=p.result.temperature_K;
        const double delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);
        for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}) {
            if(neighbor==t)continue;
            auto adjacent=probe(neighbor);
            if(std::abs(adjacent.result.properties.entropy_J_per_K-p.result.properties.entropy_J_per_K)<=
               64*std::numeric_limits<double>::epsilon()*std::max(p.scale,adjacent.scale))
                throw std::runtime_error("Ambiguous P,S temperature: locally flat entropy");
        }
        PSResult out;out.tp_result=std::move(p.result);out.target_entropy_J_per_K=r.entropy_J_per_K;out.entropy_residual_J_per_K=out.tp_result.properties.entropy_J_per_K-r.entropy_J_per_K;out.entropy_scale_J_per_K=p.scale;out.temperature_bracket_K={lo,hi};out.iterations=iterations;
        if(condensed_probe)
            out.warnings.push_back("P,S: pure condensed phases contributed to entropy during the search. Volume includes only ideal gas.");
        out.warnings.push_back("P,S: behavior between probes, entropy reference compatibility, missing catalog species and global uniqueness are unverified.");
        traces.report(out.warnings,out.tp_result);
        return out;
    };
    const double root_tolerance=r.refine_entropy ? 1e-11 : tolerance;
    // A small residual at a clipped endpoint is not a bracket. Apply the
    // iteration tolerance only after verifying that the root is inside.
    const double endpoint_tolerance=r.strict_endpoints ? 64*std::numeric_limits<double>::epsilon() : root_tolerance;
    const bool am=std::abs(fa)<=endpoint_tolerance*a.scale;
    if(node) {
        if(am)return finish(std::move(a),0);
        if(fa>0)throw PSEntropyBelowRange("P,S: entropy at the table boundary exceeds the target");
        throw InverseRootNotBracketed("P,S: entropy at the table boundary is below the target");
    }
    auto b=probe(hi);
    double fb=b.result.properties.entropy_J_per_K-r.entropy_J_per_K;
    const bool bm=std::abs(fb)<=endpoint_tolerance*b.scale;
    if(am&&bm)throw std::runtime_error("Ambiguous P,S bracket");
    if(am)return finish(std::move(a),0);if(bm)return finish(std::move(b),0);
    if(!(fa<0&&fb>0)) {
        const char* message="P,S entropy root is not bracketed by an increasing entropy curve";
        const InverseEndpointValues ends{lo,hi,a.result.properties.entropy_J_per_K,b.result.properties.entropy_J_per_K};
        if(fa>0 && fb>fa && std::isfinite(fb))throw PSEntropyBelowRange(message,ends);
        throw InverseBracketError(message,ends);
    }
    bool tried_secant=false,near_root=false;
    for(unsigned i=1;i<=max_iterations;++i) {
        check(r.budget);
        double mid=lo+(hi-lo)/2;
        // A nozzle can require a tighter root at every pressure. Once
        // inside the usual tolerance, try one interpolation in the bracket.
        // Fall back to bisection and retain all checks on every probe.
        if(r.refine_entropy && !tried_secant && near_root) {
            tried_secant=true;
            const double trial=lo-fa/(fb-fa)*(hi-lo);
            if(trial>lo && trial<hi)mid=trial;
        }
        if(mid==lo||mid==hi)throw std::runtime_error("P,S bracket exhausted without convergence");
        auto p=probe(mid);double f=p.result.properties.entropy_J_per_K-r.entropy_J_per_K;
        if(!std::isfinite(f)||f<fa-tolerance*p.scale||f>fb+tolerance*p.scale)throw std::runtime_error("P,S entropy is not monotonic in bracket");
        if(std::abs(f)<=root_tolerance*p.scale)return finish(std::move(p),i);
        near_root=std::abs(f)<=tolerance*p.scale;
        if(f<0){lo=mid;fa=f;}else {hi=mid;fb=f;}
    }
    throw std::runtime_error("P,S iteration limit reached");
}
PSResult solve_ps_with_evaluator(const PSRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& evaluator,unsigned max_iterations) {
    return solve_ps_impl(r,data,evaluator,max_iterations,InverseDomain::interval);
}
PSResult solve_ps(const PSRequest& r,const std::vector<Species>& data) {
    return solve_ps_segment(r,data,InverseDomain::interval);
}
PSResult solve_ps_segment(const PSRequest& r,const std::vector<Species>& data,InverseDomain domain) {
    return solve_ps_impl(r,data,[&](double t) {
        Request q{t,r.pressure_Pa,r.element_moles,r.candidates,r.ionized};
        q.fixed_species=r.fixed_species;
        q.budget=r.budget;
        q.allow_negligible_traces=r.allow_negligible_traces;
        q.allow_forced_zeros=r.allow_forced_zeros;
        return solve(q,data);
    },200,domain);
}
}
