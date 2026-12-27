#include "thermo.hpp"
#include "fixed_charge_check.hpp"
#include "trace_probes.hpp"
#include "entropy_balance.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
inline void checkpoint(const CalculationBudget* budget) { if(budget)budget->checkpoint(); }
const Species& find_species_with_budget(const std::vector<Species>& data,const std::string& name,const CalculationBudget* budget) {
    if(!budget)return find_species(data,name);
    for(const auto& species:data) {checkpoint(budget);if(species.name==name)return species;}
    throw std::runtime_error("Unknown or unavailable species: "+name);
}
constexpr double tolerance=1e-8+64*std::numeric_limits<double>::epsilon();
bool active(const Species& s,const ElementVector& remaining) {
    for(size_t i=0;i<element_count;i++) if(s.atoms[i]>0 && remaining[i]==0) return false;
    return true;
}
bool fixed_name(const HPRequest& r,const std::string& name) {
    return std::any_of(r.fixed_species.begin(),r.fixed_species.end(),[&](const auto& item){checkpoint(r.budget);return item.first==name;});
}
ElementVector check_ranges(const HPRequest& r,const std::vector<Species>& data) {
    bool has_elements=false;
    // With FIX the numerical floor applies to the free inventory below.
    for(double b:r.element_moles) {
        if(!std::isfinite(b) || b<0 || (r.fixed_species.empty() && b>0 && b<1e-12))
            throw std::runtime_error("Invalid HP element balance");
        has_elements|=b>0;
    }
    if(!has_elements)throw std::runtime_error("HP element balance is empty");
    ElementVector remaining=r.element_moles,used{};
    if(!r.fixed_species.empty()) {
        std::set<std::string> fixed_names;
        bool fixed_gas=false;
        for(const auto& item:r.fixed_species) {
            checkpoint(r.budget);
            if(!fixed_names.insert(item.first).second)throw std::runtime_error("Duplicate HP fixed species: "+item.first);
            if(!std::isfinite(item.second)||item.second<0 || (item.second>0 && item.second<std::numeric_limits<double>::min()))
                throw std::runtime_error("Invalid HP fixed amount: "+item.first);
            const auto& s=find_species_with_budget(data,item.first,r.budget);
            fixed_gas|=!s.condensed && item.second>0;
            if(s.charge && !r.ionized)throw std::runtime_error("Charged HP FIX requires ionized model: "+item.first);
            if(s.charge && s.condensed)throw std::runtime_error("Charged condensed HP FIX is unsupported: "+item.first);
            bool has_atoms=false;
            for(size_t i=0;i<element_count;++i) {
                const double a=s.atoms[i];
                if(!std::isfinite(a)||a<0)throw std::runtime_error("Invalid HP fixed species composition: "+item.first);
                has_atoms|=a>0;
                const double amount=a*item.second,sum=used[i]+amount;
                if(!std::isfinite(amount)||!std::isfinite(sum) || (a>0 && item.second>0 && amount==0) ||
                   (used[i]>0 && amount>0 && (sum==used[i]||sum==amount)))
                    throw std::runtime_error("HP fixed element amount cannot be represented");
                used[i]=sum;
            }
            const bool electron=item.first=="e-" && s.charge==-1 && !s.condensed && !has_atoms;
            if(!has_atoms && !electron)throw std::runtime_error("HP fixed species has no element composition: "+item.first);
            if(item.first=="e-" && !electron)throw std::runtime_error("Invalid HP fixed electron record");
        }
        bool any_remaining=false;
        for(size_t i=0;i<element_count;++i) {
            if(used[i]>remaining[i])throw std::runtime_error("HP fixed species exceed element balance");
            const double b=remaining[i];remaining[i]-=used[i];
            if(used[i]>0 && remaining[i]==b)throw std::runtime_error("HP fixed element remainder cannot be represented");
            if(remaining[i]>0 && remaining[i]<1e-12)throw std::runtime_error("Invalid HP residual element balance");
            any_remaining|=remaining[i]>0;
        }
        if(!any_remaining && !fixed_gas)throw std::runtime_error("Fully fixed HP requires a positive gas amount");
        if(any_remaining && r.candidates.empty())throw std::runtime_error("HP requires candidates for remaining elements");
    }
    bool positive=false,negative=false,electron=false;std::set<std::string> seen;
    std::vector<std::string> names=r.candidates;
    for(const auto& name:r.candidates)if(!seen.insert(name).second)throw std::runtime_error("Duplicate HP candidate: "+name);
    for(const auto& item:r.fixed_species)if(!seen.count(item.first)) {names.push_back(item.first);seen.insert(item.first);}
    seen.clear();
    for(const auto& name:names) {
        checkpoint(r.budget);
        if(!seen.insert(name).second)throw std::runtime_error("Duplicate HP candidate: "+name);
        const auto& s=find_species_with_budget(data,name,r.budget);
        if(s.charge && !r.ionized)throw std::runtime_error("Charged candidate requires ionized HP model: "+name);
        if(s.charge && s.condensed)throw std::runtime_error("Charged condensed phases are unsupported: "+name);
        bool has_atoms=false;
        for(double atom:s.atoms) {
            if(!std::isfinite(atom) || atom<0)throw std::runtime_error("Invalid HP species composition: "+name);
            has_atoms|=atom>0;
        }
        if(!has_atoms && !(r.ionized && name=="e-" && s.charge==-1 && !s.condensed))throw std::runtime_error("HP species has no element composition: "+name);
        if(name=="e-" && (has_atoms || s.charge!=-1 || s.condensed))throw std::runtime_error("Invalid electron record");
        if(!fixed_name(r,name) && !active(s,remaining)) continue;
        const auto fixed=std::find_if(r.fixed_species.begin(),r.fixed_species.end(),[&](const auto& entry){return entry.first==name;});
        const bool carrier=fixed==r.fixed_species.end() || fixed->second>0;
        if(carrier && s.charge>0)positive=true;if(carrier && s.charge<0)negative=true;
        if(s.name=="e-" && s.charge==-1 && !s.condensed) {
            if(std::any_of(s.atoms.begin(),s.atoms.end(),[](double x){return x!=0;}))throw std::runtime_error("Invalid electron record");
            electron|=carrier;
        }
        if(s.synthetic) throw std::runtime_error("HP requires NASA9 properties, not synthetic g/RT: "+name);
        auto ranges=s.intervals;
        for(const auto& interval:ranges) {
            checkpoint(r.budget);
            if(!std::isfinite(interval.minimum_K) || !std::isfinite(interval.maximum_K) || interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K ||
               std::any_of(interval.coefficients.begin(),interval.coefficients.end(),[](double c){return !std::isfinite(c);}))
                throw std::runtime_error("Invalid HP NASA interval: "+name);
        }
        std::sort(ranges.begin(),ranges.end(),[&](const Interval& a,const Interval& b){checkpoint(r.budget);return a.minimum_K<b.minimum_K;});
        for(size_t i=1;i<ranges.size();++i) {
            checkpoint(r.budget);
            const auto& a=ranges[i]; const auto& prev=ranges[i-1];
            if(a.minimum_K<prev.maximum_K && a.minimum_K<=r.maximum_K && prev.maximum_K>=r.minimum_K)
                throw std::runtime_error("HP bracket crosses overlapping data for "+name);
            if(a.minimum_K==prev.maximum_K && crosses_thermo_boundary(s,a.minimum_K,r.minimum_K,r.maximum_K)) {
                Species left=s,right=s; left.intervals={prev}; right.intervals={a};
                auto l=nasa_properties(left,a.minimum_K), u=nasa_properties(right,a.minimum_K);
                double hs=std::max({gas_constant*a.minimum_K,std::abs(l.h_J_mol),std::abs(u.h_J_mol)});
                double ss=std::max({gas_constant,std::abs(l.s_J_mol_K),std::abs(u.s_J_mol_K)});
                if(std::abs(l.h_J_mol-u.h_J_mol)>tolerance*hs || std::abs(l.s_J_mol_K-u.s_J_mol_K)>tolerance*ss)
                    throw HPDataBoundary("HP bracket crosses discontinuous data for "+name);
            }
        }
        double covered=r.minimum_K;
        for(size_t i=0;i<ranges.size() && covered<r.maximum_K;i++) {
            const auto& a=ranges[i];
            if(a.maximum_K<covered) continue;
            if(a.minimum_K>covered) throw std::runtime_error("HP bracket crosses missing data for "+name);
            covered=std::max(covered,a.maximum_K);
        }
        if(covered<r.maximum_K || (r.minimum_K==r.maximum_K && !thermo_interval_at(s,r.minimum_K)))
            throw std::runtime_error("HP bracket outside data range for "+name);
    }
    if(r.ionized && (!positive||!negative||!electron))throw std::runtime_error("Ionized HP requires electron and both signs of charge");
    return remaining;
}
double energy_scale(const HPRequest& r,const Result& out,const std::vector<Species>& data) {
    double atoms=0, species_energy=0;
    for(double b:r.element_moles) { if(!std::isfinite(b)||b<0) throw std::runtime_error("Invalid element balance"); atoms+=std::abs(b); }
    for(const auto& a:out.amounts) {
        checkpoint(r.budget);
        if(!std::isfinite(a.moles)||a.moles<0) throw std::runtime_error("Invalid HP species amount");
        species_energy+=std::abs(a.moles*nasa_properties(find_species_with_budget(data,a.name,r.budget),out.temperature_K).h_J_mol);
    }
    double e=std::max({std::abs(r.enthalpy_J),gas_constant*out.temperature_K*atoms,species_energy});
    if(!std::isfinite(e)||e<=0) throw std::runtime_error("Invalid HP energy scale");
    return e;
}
std::string quote(const std::string& s) {
    std::ostringstream o; o<<'"'; for(unsigned char c:s) { if(c=='"'||c=='\\') o<<'\\'<<c; else if(c<32) { o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec; } else o<<c; } o<<'"'; return o.str();
}
}
HPResult solve_hp_with_evaluator(const HPRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& eval,unsigned limit,InverseDomain domain) {
    checkpoint(r.budget);
    if(!std::isfinite(r.pressure_Pa)||r.pressure_Pa<=0 || !std::isfinite(r.enthalpy_J) || !std::isfinite(r.minimum_K) || !std::isfinite(r.maximum_K) || r.minimum_K<=0 || !valid_inverse_domain(domain,r.minimum_K,r.maximum_K)) throw std::runtime_error("Invalid HP pressure, enthalpy or temperature bracket");
    if(r.enthalpy_provenance!="user_direct" && r.enthalpy_provenance!="user_table_unverified") throw std::runtime_error("Invalid HP enthalpy provenance");
    for(const auto& w:r.warnings) if(w.empty()) throw std::runtime_error("Empty HP warning");
    if(r.candidates.empty() && r.fixed_species.empty()) throw std::runtime_error("HP requires candidate species");
    const auto remaining=check_ranges(r,data);
    double lo=r.minimum_K, hi=r.maximum_K;
    detail::TraceProbes traces;
    auto calc=[&](double t) {
        checkpoint(r.budget);
        auto v=[&]() -> Result {
            try {auto value=eval(t);checkpoint(r.budget);return value;}
            catch(const CalculationCancelled&) {throw;}
            catch(...) {checkpoint(r.budget);throw;}
        }();
        if(r.allow_negligible_traces)traces.observe(v);
        if(!std::isfinite(v.properties.enthalpy_J) || !std::isfinite(v.temperature_K) || v.temperature_K!=t) throw std::runtime_error("Invalid inner TP result");
        const bool verify_enthalpy=r.ionized || !r.fixed_species.empty();
        double gas=0,positive=0,negative=0;
        if(r.search_bracket || verify_enthalpy) {
            if(!std::isfinite(v.pressure_Pa) || v.pressure_Pa!=r.pressure_Pa || !std::isfinite(v.max_kkt_residual) || v.max_kkt_residual>1e-8 || v.max_kkt_residual<0)
                throw std::runtime_error("Inner TP pressure or KKT verification failed");
            if(v.ionized!=r.ionized)throw std::runtime_error("Inner TP ionization mode mismatch");
            ElementVector atoms{}; std::set<std::string> seen; double calculated_h=0,absolute_h=0;
            for(const auto& a:v.amounts) {
                checkpoint(r.budget);
                if(!seen.insert(a.name).second || (std::find(r.candidates.begin(),r.candidates.end(),a.name)==r.candidates.end() && !fixed_name(r,a.name)))throw std::runtime_error("Invalid inner TP candidate list");
                const auto& s=find_species_with_budget(data,a.name,r.budget);
                if(s.charge!=a.charge || s.condensed!=a.condensed || !std::isfinite(a.moles) || a.moles<0)throw std::runtime_error("Invalid inner TP amount metadata");
                if(!r.fixed_species.empty() && !fixed_name(r,a.name) && !active(s,remaining))
                    throw std::runtime_error("Inner TP included a species with an exhausted element: "+a.name);
                for(size_t i=0;i<element_count;++i) atoms[i]+=a.moles*s.atoms[i];
                if(verify_enthalpy) {
                    const double h=a.moles*nasa_properties(s,t).h_J_mol;
                    calculated_h+=h;absolute_h+=std::abs(h);
                }
                if(r.ionized && !a.condensed) {
                    gas+=a.moles;
                    const double q=a.moles*a.charge;
                    if(!std::isfinite(q))throw std::runtime_error("Invalid inner TP charge amount");
                    if(q>0)positive+=q;else negative-=q;
                }
            }
            for(const auto& name:r.candidates)
                if((fixed_name(r,name) || active(find_species_with_budget(data,name,r.budget),remaining)) && !seen.count(name))throw std::runtime_error("Inner TP omitted a compatible candidate");
            for(const auto& fixed:r.fixed_species) {
                checkpoint(r.budget);
                const auto it=std::find_if(v.amounts.begin(),v.amounts.end(),[&](const Amount& a){return a.name==fixed.first;});
                if(it==v.amounts.end() || it->moles!=fixed.second)throw std::runtime_error("Inner TP fixed amount failed verification: "+fixed.first);
            }
            for(size_t i=0;i<element_count;++i) {
                const double b=r.element_moles[i];
                if(!std::isfinite(b) || b<0 || !std::isfinite(atoms[i]) || std::abs(atoms[i]-b)>1e-9*std::max(b,1e-12))
                    throw std::runtime_error("Inner TP element balance failed verification");
            }
            if(verify_enthalpy) {
                double atom_count=0;for(double b:r.element_moles)atom_count+=b;
                const double scale=std::max({std::abs(r.enthalpy_J),absolute_h,gas_constant*t*atom_count});
                if(!std::isfinite(calculated_h)||!std::isfinite(scale)||scale<=0 || std::abs(calculated_h-v.properties.enthalpy_J)>1e-9*scale)
                    throw std::runtime_error("Inner TP enthalpy failed verification");
            }
        }
        if(r.ionized && gas==0) {
            if(!r.fixed_species.empty() || !detail::fully_condensed(v,r.element_moles,
                [&](const std::string& n)->const Species& {return find_species_with_budget(data,n,r.budget);}))
                throw std::runtime_error("Invalid ionized TP state without gas");
        } else if(r.ionized) {
            const double volume=gas*gas_constant*t/r.pressure_Pa;
            if(!std::isfinite(volume) || volume<=0 || !std::isfinite(v.properties.ideal_gas_volume_m3) ||
               std::abs(v.properties.ideal_gas_volume_m3-volume)>1e-9*volume)
                throw std::runtime_error("Inner TP gas volume failed verification");
            checkpoint(r.budget);
            detail::verify_ionized_charge(v,positive,negative,r.fixed_species,r.allow_negligible_traces,
                                          "Inner TP charge balance failed verification");
            checkpoint(r.budget);
        }
        checkpoint(r.budget);
        return v;
    };
    std::vector<std::string> skipped;
    auto attempt=[&](double t)->std::optional<Result> {
        try { return calc(t); }
        catch(const TPNumericalError& e) {
            if(!r.search_bracket || domain==InverseDomain::table_node)throw;
            std::ostringstream message;message<<std::setprecision(17)<<"TP probe at "<<t<<" K failed: "<<e.what();
            skipped.push_back(message.str());return std::nullopt;
        }
    };
    auto a0=attempt(lo), b0=domain==InverseDomain::interval ? attempt(hi) : std::nullopt;
    const bool searching=domain==InverseDomain::interval && (!a0 || !b0);
    if(searching) {
        // A bounded scan never bridges a failed probe. No TP failure inside
        // the finally selected bracket is suppressed by the HP iteration.
        std::optional<Result> previous;
        bool found=false;
        for(unsigned i=0;i<=64;++i) {
            checkpoint(r.budget);
            const double t=std::fma((hi-lo)/64.0,static_cast<double>(i),lo);
            auto point=i==0?a0:(i==64?b0:attempt(t));
            if(!point) {previous.reset();continue;}
            const double f=point->properties.enthalpy_J-r.enthalpy_J;
            if(!std::isfinite(f))throw std::runtime_error("Non-finite HP residual");
            if(previous) {
                const double fp=previous->properties.enthalpy_J-r.enthalpy_J;
                if((fp<=0 && f>=0)||(fp>=0 && f<=0)) {
                    a0=std::move(previous);b0=std::move(point);found=true;break;
                }
            }
            previous=std::move(point);
        }
        if(!found) {
            std::ostringstream message;message<<"HP bracket search failed within requested interval; no verified bracket found";
            for(const auto& warning:skipped)message<<"; "<<warning;
            throw std::runtime_error(message.str());
        }
        lo=a0->temperature_K;hi=b0->temperature_K;
    }
    const std::array<double,2> search_bracket{lo,hi};
    auto strict_calc=[&](double t) {
        try { return calc(t); }
        catch(const CalculationCancelled&) { throw; }
        catch(const PhaseRefinementError&) { throw; }
        catch(const std::exception& e) {
            if(!searching)throw;
            std::ostringstream message;message<<std::setprecision(17)<<"HP TP failed at "<<t<<" K within selected bracket ["<<search_bracket[0]<<", "<<search_bracket[1]<<"] K (requested ["<<r.minimum_K<<", "<<r.maximum_K<<"] K): "<<e.what();
            for(const auto& warning:skipped)message<<"; "<<warning;
            throw std::runtime_error(message.str());
        }
    };
    auto a=std::move(*a0); double fa=a.properties.enthalpy_J-r.enthalpy_J;
    if(!std::isfinite(fa)) throw std::runtime_error("Non-finite HP residual");
    auto finish=[&](Result result,unsigned steps) {
        HPResult out; out.tp_result=std::move(result); out.target_enthalpy_J=r.enthalpy_J;
        out.enthalpy_residual_J=out.tp_result.properties.enthalpy_J-r.enthalpy_J; out.energy_scale_J=energy_scale(r,out.tp_result,data);
        // A plateau around a candidate root makes temperature locally ambiguous.
        // This finite probe is conservative and does not prove global uniqueness.
        const double t=out.tp_result.temperature_K;
        const double delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);
        const double probe_min=searching?search_bracket[0]:r.minimum_K;
        const double probe_max=searching?search_bracket[1]:r.maximum_K;
        for(double neighbor:{std::max(probe_min,t-delta),std::min(probe_max,t+delta)}) {
            if(neighbor==t) continue;
            auto probe=strict_calc(neighbor);
            const double scale=std::max(out.energy_scale_J,energy_scale(r,probe,data));
            if(std::abs(probe.properties.enthalpy_J-out.tp_result.properties.enthalpy_J)<=64*std::numeric_limits<double>::epsilon()*scale &&
               std::abs(probe.properties.enthalpy_J-r.enthalpy_J)<=tolerance*scale)
                throw std::runtime_error("Ambiguous HP temperature: locally flat enthalpy");
        }
        out.temperature_bracket_K={lo,hi}; out.hp_iterations=steps; out.enthalpy_provenance=r.enthalpy_provenance; out.warnings=r.warnings;
        if(searching) {
            out.requested_temperature_bracket_K=std::array<double,2>{r.minimum_K,r.maximum_K};
            out.searched_temperature_bracket_K=search_bracket;
            out.warnings.push_back("HP used a verified subinterval after failed TP probes; excluded regions and global uniqueness were not verified.");
            out.warnings.insert(out.warnings.end(),skipped.begin(),skipped.end());
        }
        if(std::any_of(data.begin(),data.end(),[](const Species& row){return row.reference=="local_astra_bas_unverified";}))
            out.warnings.push_back("Enthalpy reference conditions and compatibility with the selected thermodynamic data are unverified.");
        else if(out.enthalpy_provenance=="user_direct") out.warnings.push_back("Direct enthalpy conditions and reference compatibility with NASA are unverified; physical applicability is unverified.");
        else out.warnings.push_back("User table enthalpy conditions and reference compatibility with NASA are unknown; physical applicability is unverified.");
        if(r.ionized)out.warnings.push_back("Ionized ideal-gas model uses a limited ion catalog; missing ions and nonideal plasma effects are not included.");
        checkpoint(r.budget);
        traces.report(out.warnings,out.tp_result);
        return out;
    };
    const bool a_matches=std::abs(fa)<=tolerance*energy_scale(r,a,data);
    if(domain==InverseDomain::table_node) {
        if(!a_matches) throw InverseRootNotBracketed("HP enthalpy root is not bracketed");
        return finish(std::move(a),0);
    }
    auto b=std::move(*b0); double fb=b.properties.enthalpy_J-r.enthalpy_J;
    if(!std::isfinite(fb)) throw std::runtime_error("Non-finite HP residual");
    const bool b_matches=std::abs(fb)<=tolerance*energy_scale(r,b,data);
    if(a_matches && b_matches) throw std::runtime_error("Ambiguous HP bracket: both endpoints match within tolerance");
    if(a_matches) return finish(a,0);
    if(b_matches) return finish(b,0);
    if((fa>0 && fb>0)||(fa<0 && fb<0)) {
        const InverseEndpointValues ends{a.temperature_K,b.temperature_K,a.properties.enthalpy_J,b.properties.enthalpy_J};
        if(fa>0 && a.temperature_K==r.minimum_K && b.temperature_K==r.maximum_K)
            throw HPEnthalpyBelowRange("HP enthalpy root is not bracketed",ends);
        throw InverseRootNotBracketed("HP enthalpy root is not bracketed",ends);
    }
    for(unsigned i=1;i<=limit;i++) {
        checkpoint(r.budget);
        double mid=lo+(hi-lo)/2; if(mid==lo||mid==hi) throw std::runtime_error("HP bracket exhausted without convergence");
        auto v=strict_calc(mid); double f=v.properties.enthalpy_J-r.enthalpy_J;
        if(!std::isfinite(f)) throw std::runtime_error("Non-finite HP residual");
        double e=energy_scale(r,v,data);
        if(std::abs(f)<=tolerance*e) return finish(v,i);
        if((fa<0&&f<0)||(fa>0&&f>0)) {lo=mid; fa=f;} else {hi=mid; fb=f;}
    }
    throw std::runtime_error("HP iteration limit reached without convergence");
}
HPResult solve_hp(const HPRequest& r,const std::vector<Species>& data) {
    return solve_hp_segment(r,data,InverseDomain::interval);
}
HPResult solve_hp_segment(const HPRequest& r,const std::vector<Species>& data,InverseDomain domain) {
    return solve_hp_with_evaluator(r,data,[&](double t) {
        Request q{t,r.pressure_Pa,r.element_moles,r.candidates,r.ionized};
        q.fixed_species=r.fixed_species;
        q.budget=r.budget;
        q.allow_negligible_traces=r.allow_negligible_traces;
        q.allow_forced_zeros=r.allow_forced_zeros;
        return solve(q,data);
    },200,domain);
}
std::string json(const HPResult& r) {
    std::ostringstream o; o<<std::setprecision(17)<<"{\"tp_result\":"<<json(r.tp_result)<<",\"target_enthalpy_J\":"<<r.target_enthalpy_J<<",\"enthalpy_residual_J\":"<<r.enthalpy_residual_J<<",\"energy_scale_J\":"<<r.energy_scale_J<<",\"temperature_bracket_K\":["<<r.temperature_bracket_K[0]<<','<<r.temperature_bracket_K[1]<<']';
    if(r.requested_temperature_bracket_K && r.searched_temperature_bracket_K) {
        o<<",\"requested_temperature_bracket_K\":["<<(*r.requested_temperature_bracket_K)[0]<<','<<(*r.requested_temperature_bracket_K)[1]<<']';
        o<<",\"searched_temperature_bracket_K\":["<<(*r.searched_temperature_bracket_K)[0]<<','<<(*r.searched_temperature_bracket_K)[1]<<']';
    }
    o<<",\"hp_iterations\":"<<r.hp_iterations<<",\"enthalpy_provenance\":"<<quote(r.enthalpy_provenance)<<",\"warnings\":[";
    for(size_t i=0;i<r.warnings.size();i++){if(i)o<<',';o<<quote(r.warnings[i]);} o<<"]}"; return o.str();
}
}
