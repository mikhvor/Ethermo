#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {
constexpr double tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
bool active(const Species& s,const HPRequest& r) {
    for(size_t i=0;i<4;i++) if(s.atoms[i]>0 && r.element_moles[i]==0) return false;
    return true;
}
void check_ranges(const HPRequest& r,const std::vector<Species>& data) {
    for(const auto& name:r.candidates) {
        const auto& s=find_species(data,name);
        if(s.condensed) throw std::runtime_error("HP supports gas candidates only: "+name);
        if(!active(s,r)) continue;
        if(s.synthetic) throw std::runtime_error("HP requires NASA9 properties, not synthetic g/RT: "+name);
        auto ranges=s.intervals;
        std::sort(ranges.begin(),ranges.end(),[](const Interval& a,const Interval& b){return a.minimum_K<b.minimum_K;});
        for(size_t i=1;i<ranges.size();++i) {
            const auto& a=ranges[i]; const auto& prev=ranges[i-1];
            if(a.minimum_K<prev.maximum_K && a.minimum_K<=r.maximum_K && prev.maximum_K>=r.minimum_K)
                throw std::runtime_error("HP bracket crosses overlapping data for "+name);
            if(a.minimum_K==prev.maximum_K && a.minimum_K>=r.minimum_K && a.minimum_K<=r.maximum_K) {
                Species left=s,right=s; left.intervals={prev}; right.intervals={a};
                auto l=nasa_properties(left,a.minimum_K), u=nasa_properties(right,a.minimum_K);
                double hs=std::max({gas_constant*a.minimum_K,std::abs(l.h_J_mol),std::abs(u.h_J_mol)});
                double ss=std::max({gas_constant,std::abs(l.s_J_mol_K),std::abs(u.s_J_mol_K)});
                if(std::abs(l.h_J_mol-u.h_J_mol)>tolerance*hs || std::abs(l.s_J_mol_K-u.s_J_mol_K)>tolerance*ss)
                    throw std::runtime_error("HP bracket crosses discontinuous data for "+name);
            }
        }
        double covered=r.minimum_K;
        for(size_t i=0;i<ranges.size() && covered<r.maximum_K;i++) {
            const auto& a=ranges[i];
            if(a.maximum_K<covered) continue;
            if(a.minimum_K>covered) throw std::runtime_error("HP bracket crosses missing data for "+name);
            covered=std::max(covered,a.maximum_K);
        }
        if(covered<r.maximum_K) throw std::runtime_error("HP bracket outside data range for "+name);
    }
}
double energy_scale(const HPRequest& r,const Result& out,const std::vector<Species>& data) {
    double atoms=0, species_energy=0;
    for(double b:r.element_moles) { if(!std::isfinite(b)||b<0) throw std::runtime_error("Invalid element balance"); atoms+=std::abs(b); }
    for(const auto& a:out.amounts) {
        if(!std::isfinite(a.moles)||a.moles<0) throw std::runtime_error("Invalid HP species amount");
        species_energy+=std::abs(a.moles*nasa_properties(find_species(data,a.name),out.temperature_K).h_J_mol);
    }
    double e=std::max({std::abs(r.enthalpy_J),gas_constant*out.temperature_K*atoms,species_energy});
    if(!std::isfinite(e)||e<=0) throw std::runtime_error("Invalid HP energy scale");
    return e;
}
std::string quote(const std::string& s) {
    std::ostringstream o; o<<'"'; for(unsigned char c:s) { if(c=='"'||c=='\\') o<<'\\'<<c; else if(c<32) { o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec; } else o<<c; } o<<'"'; return o.str();
}
}
HPResult solve_hp_with_evaluator(const HPRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& eval,unsigned limit) {
    if(!std::isfinite(r.pressure_Pa)||r.pressure_Pa<=0 || !std::isfinite(r.enthalpy_J) || !std::isfinite(r.minimum_K) || !std::isfinite(r.maximum_K) || r.minimum_K<=0 || r.maximum_K<=r.minimum_K) throw std::runtime_error("Invalid HP pressure, enthalpy or temperature bracket");
    if(r.enthalpy_provenance!="user_direct" && r.enthalpy_provenance!="user_table_unverified") throw std::runtime_error("Invalid HP enthalpy provenance");
    for(const auto& w:r.warnings) if(w.empty()) throw std::runtime_error("Empty HP warning");
    if(r.candidates.empty()) throw std::runtime_error("HP requires candidate species");
    check_ranges(r,data);
    double lo=r.minimum_K, hi=r.maximum_K;
    auto calc=[&](double t) { auto v=eval(t); if(!std::isfinite(v.properties.enthalpy_J) || !std::isfinite(v.temperature_K) || v.temperature_K!=t) throw std::runtime_error("Invalid inner TP result"); return v; };
    auto a=calc(lo), b=calc(hi); double fa=a.properties.enthalpy_J-r.enthalpy_J, fb=b.properties.enthalpy_J-r.enthalpy_J;
    if(!std::isfinite(fa)||!std::isfinite(fb)) throw std::runtime_error("Non-finite HP residual");
    auto finish=[&](Result result,unsigned steps) {
        HPResult out; out.tp_result=std::move(result); out.target_enthalpy_J=r.enthalpy_J;
        out.enthalpy_residual_J=out.tp_result.properties.enthalpy_J-r.enthalpy_J; out.energy_scale_J=energy_scale(r,out.tp_result,data);
        // A plateau around a candidate root makes temperature locally ambiguous.
        // This finite probe is conservative and does not prove global uniqueness.
        const double t=out.tp_result.temperature_K;
        const double delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);
        for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}) {
            if(neighbor==t) continue;
            auto probe=calc(neighbor);
            const double scale=std::max(out.energy_scale_J,energy_scale(r,probe,data));
            if(std::abs(probe.properties.enthalpy_J-out.tp_result.properties.enthalpy_J)<=64*std::numeric_limits<double>::epsilon()*scale &&
               std::abs(probe.properties.enthalpy_J-r.enthalpy_J)<=tolerance*scale)
                throw std::runtime_error("Ambiguous HP temperature: locally flat enthalpy");
        }
        out.temperature_bracket_K={lo,hi}; out.hp_iterations=steps; out.enthalpy_provenance=r.enthalpy_provenance; out.warnings=r.warnings;
        if(out.enthalpy_provenance=="user_direct") out.warnings.push_back("Direct enthalpy conditions and reference compatibility with NASA are unverified; physical applicability is unverified.");
        else out.warnings.push_back("User table enthalpy conditions and reference compatibility with NASA are unknown; physical applicability is unverified.");
        return out;
    };
    const bool a_matches=std::abs(fa)<=tolerance*energy_scale(r,a,data);
    const bool b_matches=std::abs(fb)<=tolerance*energy_scale(r,b,data);
    if(a_matches && b_matches) throw std::runtime_error("Ambiguous HP bracket: both endpoints match within tolerance");
    if(a_matches) return finish(a,0);
    if(b_matches) return finish(b,0);
    if((fa>0 && fb>0)||(fa<0 && fb<0)) throw std::runtime_error("HP enthalpy root is not bracketed");
    for(unsigned i=1;i<=limit;i++) {
        double mid=lo+(hi-lo)/2; if(mid==lo||mid==hi) throw std::runtime_error("HP bracket exhausted without convergence");
        auto v=calc(mid); double f=v.properties.enthalpy_J-r.enthalpy_J;
        if(!std::isfinite(f)) throw std::runtime_error("Non-finite HP residual");
        double e=energy_scale(r,v,data);
        if(std::abs(f)<=tolerance*e) return finish(v,i);
        if((fa<0&&f<0)||(fa>0&&f>0)) {lo=mid; fa=f;} else {hi=mid; fb=f;}
    }
    throw std::runtime_error("HP iteration limit reached without convergence");
}
HPResult solve_hp(const HPRequest& r,const std::vector<Species>& data) {
    return solve_hp_with_evaluator(r,data,[&](double t){return solve(Request{t,r.pressure_Pa,r.element_moles,r.candidates},data);},200);
}
std::string json(const HPResult& r) {
    std::ostringstream o; o<<std::setprecision(17)<<"{\"tp_result\":"<<json(r.tp_result)<<",\"target_enthalpy_J\":"<<r.target_enthalpy_J<<",\"enthalpy_residual_J\":"<<r.enthalpy_residual_J<<",\"energy_scale_J\":"<<r.energy_scale_J<<",\"temperature_bracket_K\":["<<r.temperature_bracket_K[0]<<','<<r.temperature_bracket_K[1]<<"],\"hp_iterations\":"<<r.hp_iterations<<",\"enthalpy_provenance\":"<<quote(r.enthalpy_provenance)<<",\"warnings\":[";
    for(size_t i=0;i<r.warnings.size();i++){if(i)o<<',';o<<quote(r.warnings[i]);} o<<"]}"; return o.str();
}
}
