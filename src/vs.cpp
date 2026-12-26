#include "vs.hpp"
#include "entropy_balance.hpp"
#include "fixed_charge_check.hpp"
#include "trace_probes.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {
void check(const CalculationBudget* b) { if(b)b->checkpoint(); }
constexpr double tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
void ranges(const Species& s,double lo,double hi) {
    if(s.synthetic)throw std::runtime_error("V,S requires NASA9 data");
    auto v=s.intervals;
    for(const auto& a:v) {
        if(!std::isfinite(a.minimum_K)||!std::isfinite(a.maximum_K)||a.minimum_K<=0||a.maximum_K<=a.minimum_K||
           std::any_of(a.coefficients.begin(),a.coefficients.end(),[](double x){return !std::isfinite(x);}))
            throw std::runtime_error("Invalid V,S NASA interval: "+s.name);
    }
    std::sort(v.begin(),v.end(),[](const auto& a,const auto& b){return a.minimum_K<b.minimum_K;});
    double covered=lo;
    for(size_t i=0;i<v.size();++i) {
        const auto& a=v[i];
        if(i && a.minimum_K<v[i-1].maximum_K && a.minimum_K<=hi && v[i-1].maximum_K>=lo)
            throw std::runtime_error("V,S bracket overlaps NASA intervals: "+s.name);
        if(i && a.minimum_K==v[i-1].maximum_K && crosses_thermo_boundary(s,a.minimum_K,lo,hi)) {
            Species left=s,right=s;left.intervals={v[i-1]};right.intervals={a};
            const auto p=nasa_properties(left,a.minimum_K),q=nasa_properties(right,a.minimum_K);
            const double scale=std::max({gas_constant,std::abs(p.s_J_mol_K),std::abs(q.s_J_mol_K)});
            const double hscale=std::max({gas_constant*a.minimum_K,std::abs(p.h_J_mol),std::abs(q.h_J_mol)});
            if(!std::isfinite(p.s_J_mol_K)||!std::isfinite(q.s_J_mol_K)||!std::isfinite(p.h_J_mol)||!std::isfinite(q.h_J_mol)||
               !std::isfinite(scale)||!std::isfinite(hscale)||std::abs(p.s_J_mol_K-q.s_J_mol_K)>tolerance*scale||std::abs(p.h_J_mol-q.h_J_mol)>tolerance*hscale)
                throw std::runtime_error("V,S bracket crosses discontinuous thermodynamic data: "+s.name);
        }
        if(covered>=hi || a.maximum_K<covered)continue;
        if(a.minimum_K>covered)throw std::runtime_error("V,S bracket crosses missing data: "+s.name);
        covered=std::max(covered,a.maximum_K);
    }
    if(covered<hi || (lo==hi && !thermo_interval_at(s,lo)))
        throw std::runtime_error("V,S bracket outside data range: "+s.name);
}
struct Probe {Result result;double scale;};
}
static VSResult solve_vs_impl(const VSRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& evaluator,
                              unsigned max_iterations,InverseDomain domain) {
    check(r.budget);
    if(!std::isfinite(r.volume_m3)||r.volume_m3<=0||!std::isfinite(r.entropy_J_per_K)||
       !std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||!valid_inverse_domain(domain,r.minimum_K,r.maximum_K)||!evaluator)
        throw std::runtime_error("Invalid V,S input");
    std::set<std::string> names;
    for(const auto& n:r.candidates) {check(r.budget);if(!names.insert(n).second)throw std::runtime_error("Duplicate V,S candidate: "+n);ranges(find_species(data,n),r.minimum_K,r.maximum_K);}
    std::set<std::string> fixed;
    ElementVector used{};
    for(const auto& f:r.fixed_species) {
        check(r.budget);
        if(!fixed.insert(f.first).second)throw std::runtime_error("Duplicate V,S fixed species: "+f.first);
        const auto& species=find_species(data,f.first);
        if(species.condensed && (!r.allow_fixed_condensate_volume || !r.allow_condensed))
            throw std::runtime_error("Volume FIX requires gas species: "+f.first);
        if(species.condensed && species.charge)
            throw std::runtime_error("Charged condensed phases are unsupported: "+f.first);
        if(!names.count(f.first))ranges(species,r.minimum_K,r.maximum_K);
        for(size_t i=0;i<element_count;++i)used[i]+=f.second*species.atoms[i];
    }
    if(names.empty() && (fixed.empty() || used!=r.element_moles))
        throw std::runtime_error("V,S requires candidates for remaining elements");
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
        if(value.temperature_K!=t||!std::isfinite(value.pressure_Pa)||value.pressure_Pa<=0||value.ionized!=r.ionized||!std::isfinite(value.max_kkt_residual)||value.max_kkt_residual<0||value.max_kkt_residual>1e-8)
            throw std::runtime_error("Invalid V,S inner equilibrium state");
        double gas=0;std::set<std::string> seen;ElementVector atoms{};double pos=0,neg=0;
        for(const auto& a:value.amounts) {
            check(r.budget);const auto& s=find_species(data,a.name);
            if(!seen.insert(a.name).second||(!names.count(a.name)&&!fixed.count(a.name))||s.condensed!=a.condensed||s.charge!=a.charge||!std::isfinite(a.moles)||a.moles<0)
                throw std::runtime_error("Invalid V,S inner species state");
            if(a.condensed && a.moles>0 && !r.allow_condensed)
                throw std::runtime_error("V,S does not support positive condensed phases or phase coexistence");
            if(!a.condensed)gas+=a.moles;for(size_t i=0;i<element_count;++i)atoms[i]+=a.moles*s.atoms[i];
            double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
        }
        if(!std::isfinite(gas)||gas<=0)throw std::runtime_error("Invalid V,S gas amount");
        for(size_t i=0;i<element_count;++i)if(!std::isfinite(atoms[i])||!std::isfinite(r.element_moles[i])||r.element_moles[i]<0||std::abs(atoms[i]-r.element_moles[i])>1e-9*std::max(r.element_moles[i],1e-12))throw std::runtime_error("V,S element balance failed");
        for(const auto& f:r.fixed_species) {const auto it=std::find_if(value.amounts.begin(),value.amounts.end(),[&](const Amount& a){return a.name==f.first;});if(it==value.amounts.end()||it->moles!=f.second)throw std::runtime_error("V,S fixed amount failed");}
        for(const auto& name:r.candidates) {const auto& species=find_species(data,name);bool active=true;for(size_t i=0;i<element_count;++i)if(species.atoms[i]>0 && remaining[i]<=0)active=false;if((active||fixed.count(name))&&!seen.count(name))throw std::runtime_error("V,S inner equilibrium omitted candidate: "+name);}
        if(r.ionized) {
            detail::verify_ionized_charge(value,pos,neg,r.fixed_species,r.allow_negligible_traces,
                                          "V,S charge balance failed");
        } else if(pos!=0||neg!=0)throw std::runtime_error("V,S unexpected charge");
        const double volume=std::exp(std::log(gas)+std::log(gas_constant)+std::log(t)-std::log(value.pressure_Pa));
        if(!std::isfinite(volume)||volume<=0||std::abs(volume-r.volume_m3)>1e-9*r.volume_m3||!std::isfinite(value.properties.ideal_gas_volume_m3)||std::abs(value.properties.ideal_gas_volume_m3-r.volume_m3)>1e-9*r.volume_m3)throw std::runtime_error("V,S ideal gas volume verification failed");
        const auto balance=detail::entropy_balance(value,gas,[&](const std::string& n)->const Species& {
            check(r.budget);return find_species(data,n);
        });
        const double entropy=balance.total,absolute=balance.absolute;
        condensed_probe|=balance.condensed;
        value.gas_only_condensed_volume_ignored=balance.condensed;
        double atom_sum=0;for(double a:r.element_moles)atom_sum+=a;
        const double scale=std::max({std::abs(r.entropy_J_per_K),absolute,gas_constant*atom_sum});
        if(!std::isfinite(entropy)||!std::isfinite(scale)||scale<=0||!std::isfinite(value.properties.entropy_J_per_K)||std::abs(entropy-value.properties.entropy_J_per_K)>1e-9*scale)
            throw std::runtime_error("V,S inner entropy verification failed");
        return Probe{std::move(value),scale};
    };
    double lo=r.minimum_K,hi=r.maximum_K;
    auto finish=[&](Probe p,unsigned iterations) {
        const double t=p.result.temperature_K;
        const double delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);
        for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}) {
            if(neighbor==t)continue;
            auto adjacent=probe(neighbor);
            if(std::abs(adjacent.result.properties.entropy_J_per_K-p.result.properties.entropy_J_per_K)<=
               64*std::numeric_limits<double>::epsilon()*std::max(p.scale,adjacent.scale))
                throw std::runtime_error("Ambiguous V,S temperature: locally flat entropy");
        }
        VSResult out;out.tv_result=std::move(p.result);out.target_entropy_J_per_K=r.entropy_J_per_K;out.entropy_residual_J_per_K=out.tv_result.properties.entropy_J_per_K-r.entropy_J_per_K;out.entropy_scale_J_per_K=p.scale;out.temperature_bracket_K={lo,hi};out.iterations=iterations;
        if(condensed_probe)
            out.warnings.push_back("V,S: pure condensed phases contributed to entropy during the search. Volume includes only ideal gas.");
        out.warnings.push_back("V,S: behavior between probes, entropy reference compatibility, missing catalog species and global uniqueness are unverified.");
        traces.report(out.warnings,out.tv_result);
        return out;
    };
    auto a=probe(lo);
    const double sa=a.result.properties.entropy_J_per_K;
    double fa=sa-r.entropy_J_per_K;
    const bool am=std::abs(fa)<=tolerance*a.scale;
    if(domain==InverseDomain::table_node) {
        if(!std::isfinite(fa))throw std::runtime_error("Non-finite V,S residual");
        if(!am)throw InverseRootNotBracketed("V,S entropy root is not bracketed",{lo,hi,sa,sa});
        return finish(std::move(a),0);
    }
    auto b=probe(hi);
    const double sb=b.result.properties.entropy_J_per_K;
    double fb=sb-r.entropy_J_per_K;
    const bool bm=std::abs(fb)<=tolerance*b.scale;
    if(am&&bm)throw std::runtime_error("Ambiguous V,S bracket");
    if(am)return finish(std::move(a),0);if(bm)return finish(std::move(b),0);
    if(!(fa<0&&fb>0)) {
        const char* message="V,S entropy root is not bracketed by an increasing entropy curve";
        const InverseEndpointValues ends{lo,hi,sa,sb};
        if(std::isfinite(fa) && std::isfinite(fb) && ((fa>0&&fb>0)||(fa<0&&fb<0)))
            throw InverseRootNotBracketed(message,ends);
        throw InverseBracketError(message,ends);
    }
    for(unsigned i=1;i<=max_iterations;++i) {
        check(r.budget);const double mid=lo+(hi-lo)/2;if(mid==lo||mid==hi)throw std::runtime_error("V,S bracket exhausted without convergence");
        auto p=probe(mid);double f=p.result.properties.entropy_J_per_K-r.entropy_J_per_K;
        if(!std::isfinite(f)||f<fa-tolerance*p.scale||f>fb+tolerance*p.scale)throw std::runtime_error("V,S entropy is not monotonic in bracket");
        if(std::abs(f)<=tolerance*p.scale)return finish(std::move(p),i);
        if(f<0){lo=mid;fa=f;}else {hi=mid;fb=f;}
    }
    throw std::runtime_error("V,S iteration limit reached");
}
VSResult solve_vs_with_evaluator(const VSRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& evaluator,unsigned max_iterations) {
    return solve_vs_impl(r,data,evaluator,max_iterations,InverseDomain::interval);
}
VSResult solve_vs(const VSRequest& r,const std::vector<Species>& data) {
    return solve_vs_segment(r,data,InverseDomain::interval);
}
VSResult solve_vs_segment(const VSRequest& r,const std::vector<Species>& data,InverseDomain domain) {
    return solve_vs_impl(r,data,[&](double t) {
        Request q{t,0,r.element_moles,r.candidates,r.ionized,r.volume_m3};
        q.fixed_species=r.fixed_species;
        q.budget=r.budget;
        q.allow_negligible_traces=r.allow_negligible_traces;
        q.allow_forced_zeros=r.allow_forced_zeros;
        q.allow_fixed_condensate_volume=r.allow_fixed_condensate_volume;
        return solve(q,data);
    },200,domain);
}
std::string json(const VSResult& r) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)
      <<"{\"tv_result\":"<<json(r.tv_result)<<",\"target_entropy_J_per_K\":"<<r.target_entropy_J_per_K
      <<",\"entropy_residual_J_per_K\":"<<r.entropy_residual_J_per_K<<",\"entropy_scale_J_per_K\":"<<r.entropy_scale_J_per_K
      <<",\"temperature_bracket_K\":["<<r.temperature_bracket_K[0]<<','<<r.temperature_bracket_K[1]<<"],\"iterations\":"<<r.iterations<<",\"warnings\":[";
    for(size_t i=0;i<r.warnings.size();++i) {
        if(i)o<<',';o<<'"';for(unsigned char c:r.warnings[i]) {
            if(c=='"'||c=='\\')o<<'\\'<<c;
            else if(c<32)o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
            else o<<c;
        }o<<'"';
    }
    return o.str()+"]}";
}
}
