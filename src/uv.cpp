#include "thermo.hpp"
#include "fixed_charge_check.hpp"
#include "trace_probes.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {
inline void checkpoint(const CalculationBudget* budget) { if(budget)budget->checkpoint(); }
const Species& find_species_with_budget(const std::vector<Species>& data,const std::string& name,const CalculationBudget* budget) {
    if(!budget)return find_species(data,name);
    for(const auto& species:data) {checkpoint(budget);if(species.name==name)return species;}
    throw std::runtime_error("Unknown or unavailable species: "+name);
}
constexpr double energy_tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
bool compatible(const Species& s,const ElementVector& remaining) {
    for(size_t i=0;i<element_count;++i)if(s.atoms[i]>0 && remaining[i]==0)return false;
    return true;
}
bool fixed_name(const UVRequest& r,const std::string& name) {
    return std::any_of(r.fixed_species.begin(),r.fixed_species.end(),[&](const auto& x){checkpoint(r.budget);return x.first==name;});
}
ElementVector check_ranges(const UVRequest& r,const std::vector<Species>& data) {
    ElementVector remaining=r.element_moles,used{}; std::set<std::string> fixed_names;
    // A trace wholly consumed by FIX has no free balance to solve.
    for(double b:remaining)if(!std::isfinite(b) || b<0 || (r.fixed_species.empty() && b>0 && b<1e-12))
        throw std::runtime_error("Invalid UV element balance");
    for(const auto& item:r.fixed_species) {
        checkpoint(r.budget);
        if(!fixed_names.insert(item.first).second)throw std::runtime_error("Duplicate UV fixed species: "+item.first);
        if(!std::isfinite(item.second)||item.second<0||(item.second>0 && item.second<std::numeric_limits<double>::min()))throw std::runtime_error("Invalid UV fixed amount: "+item.first);
        const auto& s=find_species_with_budget(data,item.first,r.budget);
        if(s.condensed && !r.allow_fixed_condensate_volume)
            throw std::runtime_error("UV FIX requires gas species: "+item.first);
        if(s.charge && !r.ionized)throw std::runtime_error("Charged UV FIX requires ionized model: "+item.first);
        bool has_atoms=false;
        for(size_t i=0;i<element_count;++i) {
            const double a=s.atoms[i];if(!std::isfinite(a)||a<0)throw std::runtime_error("Invalid UV fixed species composition: "+item.first);
            has_atoms|=a>0;const double amount=a*item.second,sum=used[i]+amount;
            if(!std::isfinite(amount)||!std::isfinite(sum) || (a>0&&item.second>0&&amount==0) || (used[i]>0&&amount>0&&(sum==used[i]||sum==amount)))
                throw std::runtime_error("UV fixed element amount cannot be represented");
            used[i]=sum;
        }
        const bool electron=item.first=="e-" && s.charge==-1 && !s.condensed && !has_atoms;
        if(!has_atoms && !electron)throw std::runtime_error("UV fixed species has no element composition: "+item.first);
        if(item.first=="e-" && !electron)throw std::runtime_error("Invalid UV fixed electron record");
    }
    bool any_remaining=false;
    for(size_t i=0;i<element_count;++i) {
        if(used[i]>remaining[i])throw std::runtime_error("UV fixed species exceed element balance");
        const double b=remaining[i];remaining[i]-=used[i];
        if(used[i]>0 && remaining[i]==b)throw std::runtime_error("UV fixed element remainder cannot be represented");
        if(remaining[i]>0&&remaining[i]<1e-12)throw std::runtime_error("Invalid UV residual element balance");
        any_remaining|=remaining[i]>0;
    }
    if(!any_remaining && std::none_of(used.begin(),used.end(),[](double n){return n>0;}))
        throw std::runtime_error("UV element balance is empty");
    if(any_remaining && r.candidates.empty())throw std::runtime_error("UV requires candidates for remaining elements");
    std::set<std::string> seen;
    std::vector<std::string> names=r.candidates;
    for(const auto& name:r.candidates)if(!seen.insert(name).second)throw std::runtime_error("Duplicate UV candidate: "+name);
    for(const auto& item:r.fixed_species)if(!seen.count(item.first)) {names.push_back(item.first);seen.insert(item.first);}
    for(const auto& name:names) {
        checkpoint(r.budget);
        const auto& s=find_species_with_budget(data,name,r.budget);
        if(s.charge && !r.ionized)throw std::runtime_error("Charged candidate requires ionized UV model: "+name);
        if(s.charge && s.condensed)throw std::runtime_error("Charged condensed phases are unsupported: "+name);
        if(!fixed_name(r,name) && !compatible(s,remaining))continue;
        if(s.synthetic)throw std::runtime_error("UV requires NASA9 properties, not synthetic g/RT: "+name);
        auto ranges=s.intervals;
        for(const auto& interval:ranges) {
            checkpoint(r.budget);
            if(!std::isfinite(interval.minimum_K) || !std::isfinite(interval.maximum_K) || interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K ||
               std::any_of(interval.coefficients.begin(),interval.coefficients.end(),[](double c){return !std::isfinite(c);}))
                throw std::runtime_error("Invalid UV NASA interval: "+name);
        }
        std::sort(ranges.begin(),ranges.end(),[&](const Interval& a,const Interval& b){checkpoint(r.budget);return a.minimum_K<b.minimum_K;});
        for(size_t i=1;i<ranges.size();++i) {
            checkpoint(r.budget);
            const auto& a=ranges[i];const auto& prev=ranges[i-1];
            if(a.minimum_K<prev.maximum_K && a.minimum_K<=r.maximum_K && prev.maximum_K>=r.minimum_K)
                throw std::runtime_error("UV bracket crosses overlapping data for "+name);
            if(a.minimum_K==prev.maximum_K && crosses_thermo_boundary(s,a.minimum_K,r.minimum_K,r.maximum_K)) {
                Species left=s,right=s;left.intervals={prev};right.intervals={a};
                const auto l=nasa_properties(left,a.minimum_K),u=nasa_properties(right,a.minimum_K);
                const double hs=std::max({gas_constant*a.minimum_K,std::abs(l.h_J_mol),std::abs(u.h_J_mol)});
                const double ss=std::max({gas_constant,std::abs(l.s_J_mol_K),std::abs(u.s_J_mol_K)});
                if(std::abs(l.h_J_mol-u.h_J_mol)>energy_tolerance*hs || std::abs(l.s_J_mol_K-u.s_J_mol_K)>energy_tolerance*ss)
                    throw std::runtime_error("UV bracket crosses discontinuous data for "+name);
            }
        }
        double covered=r.minimum_K;
        for(const auto& range:ranges) {
            if(covered>=r.maximum_K)break;
            if(range.maximum_K<covered)continue;
            if(range.minimum_K>covered)throw std::runtime_error("UV bracket crosses missing data for "+name);
            covered=std::max(covered,range.maximum_K);
        }
        if(covered<r.maximum_K || (r.minimum_K==r.maximum_K && !thermo_interval_at(s,r.minimum_K)))
            throw std::runtime_error("UV bracket outside data range for "+name);
    }
    return remaining;
}
struct Checked { Result state; double energy{}, scale{}; };
Checked check_state(const UVRequest& r,const std::vector<Species>& data,const ElementVector& remaining,Result v,double t) {
    if(!std::isfinite(v.temperature_K)||v.temperature_K!=t||!std::isfinite(v.pressure_Pa)||v.pressure_Pa<=0 ||
       !std::isfinite(v.properties.enthalpy_J)||!std::isfinite(v.properties.ideal_gas_volume_m3) ||
       v.properties.ideal_gas_volume_m3<=0 || v.ionized!=r.ionized ||
       !std::isfinite(v.max_kkt_residual)||v.max_kkt_residual<0||v.max_kkt_residual>1e-8)
        throw std::runtime_error("Invalid inner TV result");
    if(std::abs(v.properties.ideal_gas_volume_m3-r.volume_m3)>1e-9*r.volume_m3)
        throw std::runtime_error("Inner TV volume balance failed verification");
    ElementVector balance{};double gas=0,positive=0,negative=0,atom_sum=0,h=0,h_abs=0;
    std::set<std::string> seen;
    for(const auto& amount:v.amounts) {
        checkpoint(r.budget);
        if(!seen.insert(amount.name).second || (std::find(r.candidates.begin(),r.candidates.end(),amount.name)==r.candidates.end() && !fixed_name(r,amount.name)))
            throw std::runtime_error("Invalid inner TV candidate list");
        const auto& s=find_species_with_budget(data,amount.name,r.budget);
        if(s.condensed!=amount.condensed || s.charge!=amount.charge || !std::isfinite(amount.moles)||amount.moles<0 || (!r.ionized && s.charge))
            throw std::runtime_error("Invalid inner TV species metadata");
        if(!fixed_name(r,amount.name) && !compatible(s,remaining))
            throw std::runtime_error("Inner TV returned a candidate incompatible with remaining elements");
        for(size_t e=0;e<element_count;++e)balance[e]+=amount.moles*s.atoms[e];
        if(!s.condensed)gas+=amount.moles;
        const double q=amount.moles*s.charge;
        if(q>0)positive+=q;else negative-=q;
        const double contribution=amount.moles*nasa_properties(s,t).h_J_mol;
        h+=contribution;h_abs+=std::abs(contribution);
    }
    for(const auto& name:r.candidates)if((fixed_name(r,name)||compatible(find_species_with_budget(data,name,r.budget),remaining)) && !seen.count(name))throw std::runtime_error("Inner TV omitted a compatible candidate");
    for(const auto& fixed:r.fixed_species) {
        checkpoint(r.budget);
        const auto it=std::find_if(v.amounts.begin(),v.amounts.end(),[&](const Amount& a){return a.name==fixed.first;});
        if(it==v.amounts.end() || it->moles!=fixed.second)throw std::runtime_error("Inner TV fixed amount failed verification: "+fixed.first);
    }
    for(size_t e=0;e<element_count;++e) {
        const double b=r.element_moles[e];
        if(!std::isfinite(b)||b<0 || !std::isfinite(balance[e]))throw std::runtime_error("Invalid UV element balance");
        atom_sum+=b;
        if(std::abs(balance[e]-b)>(b>0?1e-9*b:1e-15))throw std::runtime_error("Inner TV element balance failed verification");
    }
    if(!(gas>0) || !std::isfinite(gas))throw std::runtime_error("UV requires a positive gas phase");
    const double reconstructed_volume=std::exp(std::log(gas)+std::log(gas_constant)+std::log(t)-std::log(v.pressure_Pa));
    if(!std::isfinite(reconstructed_volume)||reconstructed_volume<=0 || std::abs(reconstructed_volume-r.volume_m3)>1e-9*r.volume_m3)
        throw std::runtime_error("Inner TV equation of state failed verification");
    if(r.ionized) {
        checkpoint(r.budget);
        detail::verify_ionized_charge(v,positive,negative,r.fixed_species,r.allow_negligible_traces,
                                      "Inner TV charge balance failed verification");
        checkpoint(r.budget);
    }
    const double pv=v.pressure_Pa*r.volume_m3;
    if(!std::isfinite(pv)||pv<=0 || !std::isfinite(h)||!std::isfinite(h_abs)||!std::isfinite(atom_sum))throw std::runtime_error("Invalid UV energy scale");
    const double scale=std::max({std::abs(r.internal_energy_J),gas_constant*t*atom_sum,h_abs,std::abs(pv)});
    if(!std::isfinite(scale)||scale<=0 || std::abs(h-v.properties.enthalpy_J)>1e-9*scale)
        throw std::runtime_error("Inner TV enthalpy failed verification");
    const double energy=v.properties.enthalpy_J-pv;
    if(!std::isfinite(energy))throw std::runtime_error("Non-finite UV internal energy");
    return {std::move(v),energy,scale};
}
std::string quote(const std::string& value) {
    std::ostringstream o;o<<'"';for(unsigned char c:value) {if(c=='"'||c=='\\')o<<'\\'<<c;else if(c<32)o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else o<<c;}o<<'"';return o.str();
}
}
static UVResult solve_uv_impl(const UVRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& eval,
                              unsigned limit,InverseDomain domain) {
    checkpoint(r.budget);
    if(!std::isfinite(r.volume_m3)||r.volume_m3<=0 || !std::isfinite(r.internal_energy_J) ||
       !std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||!valid_inverse_domain(domain,r.minimum_K,r.maximum_K))
        throw std::runtime_error("Invalid UV volume, internal energy or temperature bracket");
    if(!eval)throw std::runtime_error("UV requires TV evaluator");
    const auto remaining=check_ranges(r,data);
    double lo=r.minimum_K,hi=r.maximum_K;
    detail::TraceProbes traces;
    const auto calc=[&](double t){
        checkpoint(r.budget);
        auto value=[&]() -> Result {
            try {auto v=eval(t);checkpoint(r.budget);return v;}
            catch(const CalculationCancelled&) {throw;}
            catch(...) {checkpoint(r.budget);throw;}
        }();
        if(r.allow_negligible_traces)traces.observe(value);
        auto checked=check_state(r,data,remaining,std::move(value),t);
        checkpoint(r.budget);
        return checked;
    };
    auto finish=[&](Checked state,unsigned steps) {
        UVResult out;out.target_internal_energy_J=r.internal_energy_J;out.internal_energy_residual_J=state.energy-r.internal_energy_J;
        out.energy_scale_J=state.scale;out.tv_result=std::move(state.state);
        const double t=out.tv_result.temperature_K,delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);
        for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}) {
            if(neighbor==t)continue;
            const auto probe=calc(neighbor);const double scale=std::max(out.energy_scale_J,probe.scale);
            if(std::abs(probe.energy-state.energy)<=64*std::numeric_limits<double>::epsilon()*scale &&
               std::abs(probe.energy-r.internal_energy_J)<=energy_tolerance*scale)
                throw std::runtime_error("Ambiguous UV temperature: locally flat internal energy");
        }
        out.temperature_bracket_K={lo,hi};out.uv_iterations=steps;
        if(std::any_of(data.begin(),data.end(),[](const Species& row){return row.reference=="local_astra_bas_unverified";}))
            out.warnings.push_back("Internal energy reference conditions and compatibility with the selected thermodynamic data are unverified.");
        else out.warnings.push_back("Direct internal energy conditions and reference compatibility with NASA are unverified; physical applicability is unverified.");
        if(std::any_of(out.tv_result.amounts.begin(),out.tv_result.amounts.end(),[](const Amount& x){return x.condensed && x.moles>0;})) {
            if(r.allow_fixed_condensate_volume)out.tv_result.gas_only_condensed_volume_ignored=true;
            out.warnings.push_back("Condensed phase volume is neglected; specified volume is the ideal gas volume, not verified total physical volume.");
        }
        if(r.ionized)out.warnings.push_back("Ionized ideal-gas model uses a limited ion catalog; missing ions and nonideal plasma effects are not included.");
        checkpoint(r.budget);
        traces.report(out.warnings,out.tv_result);
        return out;
    };
    auto a=calc(lo);
    double fa=a.energy-r.internal_energy_J;
    if(!std::isfinite(fa))throw std::runtime_error("Non-finite UV residual");
    const bool am=std::abs(fa)<=energy_tolerance*a.scale;
    if(domain==InverseDomain::table_node) {
        if(!am)throw InverseRootNotBracketed("UV internal energy root is not bracketed",{lo,hi,a.energy,a.energy});
        return finish(std::move(a),0);
    }
    auto b=calc(hi);
    double fb=b.energy-r.internal_energy_J;
    if(!std::isfinite(fb))throw std::runtime_error("Non-finite UV residual");
    const bool bm=std::abs(fb)<=energy_tolerance*b.scale;
    if(am&&bm)throw std::runtime_error("Ambiguous UV bracket: both endpoints match within tolerance");
    if(am)return finish(std::move(a),0);
    if(bm)return finish(std::move(b),0);
    if((fa>0&&fb>0)||(fa<0&&fb<0))
        throw InverseRootNotBracketed("UV internal energy root is not bracketed",{lo,hi,a.energy,b.energy});
    for(unsigned i=1;i<=limit;++i) {
        checkpoint(r.budget);
        const double mid=lo+(hi-lo)/2;if(mid==lo||mid==hi)throw std::runtime_error("UV bracket exhausted without convergence");
        auto state=calc(mid);const double f=state.energy-r.internal_energy_J;
        if(!std::isfinite(f))throw std::runtime_error("Non-finite UV residual");
        if(std::abs(f)<=energy_tolerance*state.scale)return finish(std::move(state),i);
        if((fa<0&&f<0)||(fa>0&&f>0)) {lo=mid;fa=f;}else {hi=mid;fb=f;}
    }
    throw std::runtime_error("UV iteration limit reached without convergence");
}
UVResult solve_uv_with_evaluator(const UVRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& eval,unsigned limit) {
    return solve_uv_impl(r,data,eval,limit,InverseDomain::interval);
}
UVResult solve_uv(const UVRequest& r,const std::vector<Species>& data) {
    return solve_uv_segment(r,data,InverseDomain::interval);
}
void UVVolumeProbes::report(UVResult& out) const {
    if(std::any_of(out.tv_result.amounts.begin(),out.tv_result.amounts.end(),
                   [](const Amount& a){return a.condensed && a.moles>0;}))
        out.tv_result.gas_only_condensed_volume_ignored=true;
    else if(condensed)
        out.warnings.push_back("Condensed phase occurred in a UV search probe; its volume was neglected in that probe.");
}
UVResult solve_uv_segment(const UVRequest& r,const std::vector<Species>& data,InverseDomain domain,UVVolumeProbes* probes) {
    return solve_uv_impl(r,data,[&](double t) {
        Request q{t,0,r.element_moles,r.candidates,r.ionized,r.volume_m3};
        q.fixed_species=r.fixed_species;
        q.budget=r.budget;
        q.allow_negligible_traces=r.allow_negligible_traces;
        q.allow_forced_zeros=r.allow_forced_zeros;
        q.allow_fixed_condensate_volume=r.allow_fixed_condensate_volume;
        auto state=solve(q,data);
        if(probes && !probes->condensed)
            probes->condensed=std::any_of(state.amounts.begin(),state.amounts.end(),
                                          [](const Amount& a){return a.condensed && a.moles>0;});
        return state;
    },200,domain);
}
std::string json(const UVResult& r) {
    std::ostringstream o;o<<std::setprecision(17)<<"{\"tv_result\":"<<json(r.tv_result)<<",\"target_internal_energy_J\":"<<r.target_internal_energy_J
    <<",\"internal_energy_residual_J\":"<<r.internal_energy_residual_J<<",\"energy_scale_J\":"<<r.energy_scale_J
    <<",\"temperature_bracket_K\":["<<r.temperature_bracket_K[0]<<','<<r.temperature_bracket_K[1]<<"],\"uv_iterations\":"<<r.uv_iterations<<",\"warnings\":[";
    for(size_t i=0;i<r.warnings.size();++i){if(i)o<<',';o<<quote(r.warnings[i]);}o<<"]}";return o.str();
}
}
