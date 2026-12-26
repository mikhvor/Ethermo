#include "pure_ps.hpp"
#include "phase_balances.hpp"
#include "mx_ps.hpp"
#include "ion_mx_inverse.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <set>
#include <stdexcept>
namespace ethermo {
namespace testing {
thread_local std::function<void(double,Result*)> pure_ps_local_probe_hook;
thread_local std::function<void()> pure_ps_local_before_inverse_hook;
thread_local std::function<void(double)> pure_ps_local_before_fallback_hook;
thread_local std::function<void(double)> pure_ps_local_before_ideal_hook;
void set_pure_ps_local_probe_hook(std::function<void(double,Result*)> hook){pure_ps_local_probe_hook=std::move(hook);}
void set_pure_ps_local_before_inverse_hook(std::function<void()> hook){pure_ps_local_before_inverse_hook=std::move(hook);}
void set_pure_ps_local_before_fallback_hook(std::function<void(double)> hook){pure_ps_local_before_fallback_hook=std::move(hook);}
void set_pure_ps_local_before_ideal_hook(std::function<void(double)> hook){pure_ps_local_before_ideal_hook=std::move(hook);}
}
namespace {
bool verified_nosol_join(const Species& s,double boundary,const CalculationBudget* budget) {
    if(budget)budget->checkpoint();
    for(size_t i=0;i<s.intervals.size();++i) {
        if(budget)budget->checkpoint();
        const auto& r=s.intervals[i];
        if(!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||r.maximum_K<=r.minimum_K||
           (i && r.minimum_K<s.intervals[i-1].maximum_K))return false;
    }
    for(size_t i=1;i<s.intervals.size();++i) {
        if(budget)budget->checkpoint();
        const auto& left=s.intervals[i-1];const auto& right=s.intervals[i];
        if(left.maximum_K!=boundary || right.minimum_K!=boundary)continue;
        if(left.origin!=IntervalOrigin::nosol_constant_cp_extension || right.origin!=IntervalOrigin::source ||
           !(std::nextafter(boundary,left.minimum_K)>left.minimum_K) ||
           !(std::nextafter(boundary,right.maximum_K)<right.maximum_K))return false;
        for(const auto index:{0u,1u,3u,4u,5u,6u})if(left.coefficients[index]!=0.0)return false;
        try {
            Species a=s,b=s;a.intervals={left};b.intervals={right};
            const auto x=nasa_properties(a,boundary),y=nasa_properties(b,boundary);
            const auto close=[](double u,double v,double scale) {
                return std::isfinite(u)&&std::isfinite(v)&&std::isfinite(scale)&&scale>0&&std::abs(u-v)<=1e-10*std::max({scale,std::abs(u),std::abs(v)});
            };
            return x.cp_J_mol_K>0 && y.cp_J_mol_K>0 &&
                close(x.cp_J_mol_K,y.cp_J_mol_K,gas_constant) &&
                close(x.h_J_mol,y.h_J_mol,gas_constant*boundary) &&
                close(x.s_J_mol_K,y.s_J_mol_K,gas_constant) && close(x.g_rt,y.g_rt,1.0);
        } catch(const CalculationCancelled&) {throw;} catch(const std::exception&) {return false;}
    }
    return false;
}
}
namespace {
template<size_t N> void trace_text(std::array<char,N>& dst,const char* text,LocalPSTrace* trace) noexcept {
    size_t i=0; if(!text)return;
    for(;i+1<N && text[i];++i){const unsigned char c=static_cast<unsigned char>(text[i]);dst[i]=(c>=32 && c<127)?static_cast<char>(c):'?';}
    dst[i]=0;if(text[i] && trace)++trace->truncated_strings;
}
std::string bounded_error(const std::exception& e) {std::string s=e.what();if(s.size()>256)s.resize(256);return s;}
enum class Recovery { none, ionized, all };
IdealTPResult local_tp(const IdealTPRequest& q,bool ionized,const std::vector<Species>& data,
                       Recovery recovery,bool* used=nullptr,std::string* primary=nullptr,LocalPSTrace* trace=nullptr,LocalTraceProbe* probe=nullptr,bool* ordinary_started=nullptr) {
    if(used)*used=false;
    if(ordinary_started)*ordinary_started=false;
    if(probe)probe->solver=LocalProbeSolver::ideal;
    try {if(recovery!=Recovery::none && testing::pure_ps_local_before_ideal_hook)testing::pure_ps_local_before_ideal_hook(q.temperature_K);return ionized?solve_ion_ideal_tp(q,data):solve_ideal_tp(q,data);}
    catch(const TPSingularError& e) {
        if(recovery==Recovery::none || (!ionized && recovery!=Recovery::all))throw;
        const auto first=bounded_error(e);
        if(probe)trace_text(probe->primary_error,e.what(),trace);
        if(primary)*primary=first;
        try {
        if(q.budget)q.budget->checkpoint();
        if(testing::pure_ps_local_before_fallback_hook)testing::pure_ps_local_before_fallback_hook(q.temperature_K);
        Request req{q.temperature_K,q.pressure_Pa,q.element_moles,q.gas_species,ionized};
        for(const auto& group:q.condensed_groups){if(group.size()!=1)throw std::runtime_error("Local P,S requires pure condensed phases");req.candidates.push_back(group[0]);}
        req.budget=q.budget;
        IdealTPResult result;if(probe)probe->solver=LocalProbeSolver::ordinary;if(ordinary_started)*ordinary_started=true;result.result=solve(req,data);
        if(result.result.amounts.size()!=req.candidates.size())throw std::runtime_error("Local P,S alternate TP omitted species");
        for(size_t i=0;i<req.candidates.size();++i){
            if(q.budget)q.budget->checkpoint();
            if(result.result.amounts[i].name!=req.candidates[i])throw std::runtime_error("Local P,S alternate TP changed species order");
            result.phase_indices.push_back(i<q.gas_species.size()?0:1+i-q.gas_species.size());
        }
        if(used)*used=true;
        return result;
        } catch(const CalculationCancelled&) {throw;}
          catch(const std::exception& failure) {
            if(primary)throw;
            std::throw_with_nested(PurePSAlternateFailure(first,bounded_error(failure)));
        }
    }
}
}
static void preflight(const PSRequest& request,const std::vector<Species>& data,std::set<double>* path_joins,bool check_alkali_dimers=false) {
    auto check=[&]{if(request.budget)request.budget->checkpoint();};
    check();
    if(!std::isfinite(request.pressure_Pa)||request.pressure_Pa<=0 ||
       !std::isfinite(request.entropy_J_per_K) || !std::isfinite(request.minimum_K) ||
       !std::isfinite(request.maximum_K) || request.minimum_K<=0 || request.maximum_K<=request.minimum_K)
        throw std::runtime_error("Invalid pure P,S request");
    if(!request.fixed_species.empty())throw std::runtime_error("P,S pure phase solver does not support FIX");
    bool any_element=false;
    for(double value:request.element_moles){
        if(!std::isfinite(value)||value<0)throw std::runtime_error("Invalid pure P,S inventory");
        any_element |= value>0;
    }
    if(!any_element)throw std::runtime_error("Empty pure P,S inventory");
    std::set<std::string> seen;
    std::vector<const Species*> condensed;
    bool gas=false, electron=false;
    for(const auto& name:request.candidates) {
        check();if(!seen.insert(name).second)throw std::runtime_error("Duplicate P,S candidate: "+name);
        const auto& s=find_species(data,name);
        bool compatible=true;
        for(size_t e=0;e<element_count;++e) {
            if(s.atoms[e]>0 && request.element_moles[e]==0)compatible=false;
        }
        if(!compatible)continue;
        if(s.condensed) {if(s.charge)throw std::runtime_error("Invalid P,S condensed phase");condensed.push_back(&s);}
        else {gas=true;electron |= s.name=="e-" && s.charge==-1;}
        if(!request.ionized && s.charge)throw std::runtime_error("Charged P,S candidate requires ionization");
        if(s.intervals.size()>128)throw std::runtime_error("Pure P,S local preflight interval limit exceeded: "+s.name);
        check();
        const auto validate=[&](double low,double high) {
            if(request.ionized)validate_ion_mx_species_range(s,low,high);
            else validate_mx_ps_species_range(s,low,high);
        };
        // Defer only these original NASA joins to the mixture check.
        // The alkali dimer exceptions require a segmented equilibrium path.
        const double edge=name=="C(gr)" ? 600. : check_alkali_dimers && (name=="Na2" || name=="K2") ? 1000. : 0.;
        if(path_joins && &data==&nasa_species() &&
           request.minimum_K<edge && request.maximum_K>=edge) {
            validate(request.minimum_K,std::nextafter(edge,0.));
            validate(edge,request.maximum_K);
            path_joins->insert(edge);
        } else validate(request.minimum_K,request.maximum_K);
        check();
    }
    if(!gas)throw std::runtime_error("P,S requires a gas candidate");
    if(request.ionized && !electron)throw std::runtime_error("Ion MX requires e-");
    if(request.ionized) {
        const auto& e=find_species(data,"e-");
        if(e.charge!=-1 || e.condensed || std::any_of(e.atoms.begin(),e.atoms.end(),[](double x){return x!=0;}))
            throw std::runtime_error("Invalid electron");
    }
    for(const auto& s:data) {
        check();if(!s.condensed || s.synthetic || s.charge)continue;
        bool compatible=true;
        for(size_t e=0;e<element_count;++e)if(s.atoms[e]>0 && request.element_moles[e]==0)compatible=false;
        if(!compatible)continue;
        for(const auto& range:s.intervals)for(double boundary:{range.minimum_K,range.maximum_K}) {
            check();
            if(!(boundary>request.minimum_K && boundary<request.maximum_K) || verified_nosol_join(s,boundary,request.budget))continue;
            // Both sides must be covered even for the deferred 600 K check.
            if(path_joins && s.name=="C(gr)" && seen.count(s.name) &&
               s.astra_point_fits.empty() && !s.astra_transition_fits) {
                const auto* lo=thermo_interval_at(s,std::nextafter(boundary,request.minimum_K));
                const auto* hi=thermo_interval_at(s,std::nextafter(boundary,request.maximum_K));
                if(lo && hi && lo->maximum_K==boundary && hi->minimum_K==boundary &&
                   lo->origin==IntervalOrigin::source && hi->origin==IntervalOrigin::source &&
                   thermo_interval_at(s,boundary)==hi) {
                    path_joins->insert(boundary);
                    continue;
                }
            }
            throw std::runtime_error("P,S interval crosses a condensed-phase data boundary: "+s.name);
        }
    }
    for(size_t i=0;i<condensed.size();++i)for(size_t j=i+1;j<condensed.size();++j) {
        check();if(condensed[i]->atoms==condensed[j]->atoms)
            throw std::runtime_error("P,S cannot verify latent heat between competing phases");
    }
}
void preflight_pure_ps(const PSRequest& request,const std::vector<Species>& data) {
    preflight(request,data,nullptr);
}
std::vector<double> preflight_pa_path(const PSRequest& request,const std::vector<Species>& data,bool check_alkali_dimers) {
    std::set<double> joins;
    preflight(request,data,&joins,check_alkali_dimers);
    return {joins.begin(),joins.end()};
}
static PSResult solve_pure_ps_impl(const PSRequest& request,const std::vector<Species>& data,Recovery recovery,bool* alternate_used=nullptr,
                                   InverseDomain domain=InverseDomain::interval) {
    auto check=[&]{if(request.budget)request.budget->checkpoint();};
    check();
    if(!request.fixed_species.empty()) throw std::runtime_error("P,S pure phase solver does not support FIX");
    std::set<std::string> seen;
    IdealTPRequest base; base.pressure_Pa=request.pressure_Pa;base.element_moles=request.element_moles;base.budget=request.budget;
    std::vector<const Species*> gases,solids,zero_phases;
    for(const auto& name:request.candidates) {
        check();
        if(!seen.insert(name).second)throw std::runtime_error("Duplicate P,S candidate: "+name);
        const auto& s=find_species(data,name);
        bool compatible=true;
        for(size_t e=0;e<element_count;++e)if(s.atoms[e]>0 && request.element_moles[e]==0)compatible=false;
        if(!compatible)continue;
        (s.condensed?solids:gases).push_back(&s);
    }
    if(request.allow_forced_zeros && !request.ionized)
        zero_phases=detail::reduce_neutral_candidates(request.element_moles,gases,solids,request.budget);
    for(const auto* gas:gases)base.gas_species.push_back(gas->name);
    for(const auto* phase:solids)base.condensed_groups.push_back({phase->name});
    const std::vector<unsigned> ids(solids.size(),0);
    for(const auto& s:data) {
        check();
        if(!s.condensed || s.synthetic || s.charge)continue;
        bool compatible=true;
        for(size_t e=0;e<element_count;++e)if(s.atoms[e]>0 && request.element_moles[e]==0)compatible=false;
        if(!compatible)continue;
        for(const auto& range:s.intervals) {
            check();
            for(double boundary:{range.minimum_K,range.maximum_K})
                if(boundary>request.minimum_K && boundary<request.maximum_K && !verified_nosol_join(s,boundary,request.budget))
                    throw std::runtime_error("P,S interval crosses a condensed-phase data boundary: "+s.name);
        }
    }
    for(size_t i=0;i<base.condensed_groups.size();++i) {
        check();const auto& a=find_species(data,base.condensed_groups[i][0]);
        for(size_t j=i+1;j<base.condensed_groups.size();++j) {
            check();const auto& b=find_species(data,base.condensed_groups[j][0]);
            if(a.atoms==b.atoms)throw std::runtime_error("P,S cannot verify latent heat between competing phases");
        }
    }
    PSRequest filtered=request;filtered.candidates=base.gas_species;
    for(const auto& group:base.condensed_groups)filtered.candidates.push_back(group[0]);
    auto evaluate=[&](double t) {
        check();auto q=base;q.temperature_K=t;
        bool alternate=false;
        auto value=local_tp(q,request.ionized,data,recovery,&alternate);
        if(alternate && alternate_used)*alternate_used=true;
        value.result.ideal_solution_model=false;
        return value;
    };
    PSResult result;
    if(request.ionized) {
        IonMXInverseRequest q{request.pressure_Pa,request.entropy_J_per_K,request.minimum_K,request.maximum_K,request.element_moles,filtered.candidates,request.budget};
        q.refine_entropy=request.refine_entropy;
        auto x=solve_ion_mx_inverse(q,IonMXProperty::entropy,data,base.gas_species,base.condensed_groups,ids,evaluate,200,domain);
        result.tp_result=std::move(x.tp_result);result.target_entropy_J_per_K=x.target;result.entropy_residual_J_per_K=x.residual;
        result.entropy_scale_J_per_K=x.scale;result.temperature_bracket_K=x.temperature_bracket_K;result.iterations=x.iterations;
    } else result=solve_mx_ps_with_evaluator(filtered,data,base.gas_species,base.condensed_groups,ids,evaluate,200,domain);
    for(const auto* phase:zero_phases)result.tp_result.amounts.push_back({phase->name,phase->condensed,0.});
    result.warnings.clear();
    result.warnings.push_back("P,S: phase stability and continuity between evaluated points and global uniqueness are not established; condensed volume is unavailable.");
    return result;
}
PSResult solve_pure_ps(const PSRequest& request,const std::vector<Species>& data) {return solve_pure_ps_impl(request,data,Recovery::none);}
PSResult solve_pure_ps_segment(const PSRequest& request,const std::vector<Species>& data,InverseDomain domain) {
    // A cold endpoint can exhaust the ideal-solution method even for
    // pure phases. Keep the candidate and phase checks on the TP retry.
    bool alternate=false;
    auto result=solve_pure_ps_impl(request,data,Recovery::all,&alternate,domain);
    if(alternate)result.warnings.push_back("Frex P,S. Для части температур равновесие проверено повторным расчётом P,T.");
    return result;
}
PSResult solve_pa_segment(const PSRequest& request,const std::vector<Species>& data,InverseDomain domain,bool& alternate) {
    return solve_pure_ps_impl(request,data,Recovery::all,&alternate,domain);
}
static PurePSLocalResult solve_local(const PSRequest& original,const std::vector<Species>& data,LocalPSTrace* trace,bool* pa_alternate) {
    const auto recovery=pa_alternate ? Recovery::all : Recovery::ionized;
    CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
    PSRequest request=original;
    if(trace){trace->entered=true;trace->requested_temperature_K={original.minimum_K,original.maximum_K};}
    if(!request.budget)request.budget=&local;
    request.budget->checkpoint();
    preflight_pure_ps(request,data);
    IdealTPRequest base; base.pressure_Pa=request.pressure_Pa;
    base.element_moles=request.element_moles; base.budget=request.budget;
    for(const auto& name:request.candidates) {
        request.budget->checkpoint();const auto& species=find_species(data,name);
        bool compatible=true;
        for(size_t e=0;e<element_count;++e)if(species.atoms[e]>0 && request.element_moles[e]==0)compatible=false;
        if(!compatible)continue;
        if(species.condensed)base.condensed_groups.push_back({name});else base.gas_species.push_back(name);
    }
    struct Probe {double t{},residual{};std::set<std::string> active;bool ok{};};
    std::vector<Probe> samples;
    PurePSLocalResult out;out.requested_temperature_K={request.minimum_K,request.maximum_K};
    constexpr unsigned count=16;
    for(unsigned i=0;i<=count;++i) {
        double t=request.minimum_K+(request.maximum_K-request.minimum_K)*(double(i)/count);
        if(i==count)t=request.maximum_K;
        auto* entry=trace?&trace->probes[i]:nullptr;
        if(entry){entry->temperature_K=t;entry->status=LocalProbeStatus::started;}
        Probe probe;probe.t=t;PurePSLocalProbe report;report.temperature_K=t;bool ordinary_started=false;
        try {
            request.budget->checkpoint();
            if(testing::pure_ps_local_probe_hook)testing::pure_ps_local_probe_hook(t,nullptr);
            auto q=base;q.temperature_K=t;
            bool alternate=false;
            report.solver="ideal_tp";
            auto value=local_tp(q,request.ionized,data,recovery,&alternate,&report.primary_error,trace,entry,&ordinary_started);
            if(alternate && pa_alternate)*pa_alternate=true;
            report.solver=alternate?"ordinary_tp":"ideal_tp";
            if(testing::pure_ps_local_probe_hook)testing::pure_ps_local_probe_hook(t,&value.result);
            request.budget->checkpoint();const auto& state=value.result;
            if(state.temperature_K!=t || state.pressure_Pa!=request.pressure_Pa ||
               !std::isfinite(state.properties.entropy_J_per_K))throw std::runtime_error("Invalid pure P,S local probe");
            probe.residual=state.properties.entropy_J_per_K-request.entropy_J_per_K;
            if(!std::isfinite(probe.residual))throw std::runtime_error("Invalid pure P,S local residual");
            for(const auto& amount:state.amounts) {
                if(!std::isfinite(amount.moles)||amount.moles<0)throw std::runtime_error("Invalid pure P,S local amount");
                if(amount.condensed && amount.moles>0)probe.active.insert(amount.name);
            }
            probe.ok=true;report.successful=true;
            report.entropy_residual_J_per_K=probe.residual;
            report.active_condensed_phases.assign(probe.active.begin(),probe.active.end());
            if(entry){entry->status=LocalProbeStatus::ok;entry->has_residual=true;entry->entropy_residual_J_per_K=probe.residual;}
        } catch(const CalculationCancelled&) {if(entry)entry->status=LocalProbeStatus::cancelled;throw;}
          catch(const TPSingularError& e) {if(entry){entry->status=LocalProbeStatus::error;trace_text(entry->error,e.what(),trace);}try{request.budget->checkpoint();}catch(const CalculationCancelled&){if(entry)entry->status=LocalProbeStatus::cancelled;throw;}if(ordinary_started)report.solver="ordinary_tp";report.error=bounded_error(e);}
          catch(const TPNumericalError& e) {if(entry){entry->status=LocalProbeStatus::error;trace_text(entry->error,e.what(),trace);}try{request.budget->checkpoint();}catch(const CalculationCancelled&){if(entry)entry->status=LocalProbeStatus::cancelled;throw;}if(report.primary_error.empty())throw;if(ordinary_started)report.solver="ordinary_tp";report.error=bounded_error(e);}
          catch(const std::exception& e) {if(entry){entry->status=LocalProbeStatus::error;trace_text(entry->error,e.what(),trace);}throw;}
          catch(...) {if(entry){entry->status=LocalProbeStatus::error;trace_text(entry->error,"unknown error",trace);}throw;}
        samples.push_back(std::move(probe));out.probes.push_back(std::move(report));
    }
    std::optional<std::array<double,2>> bracket;
    std::set<std::string> bracket_active;
    for(size_t i=1;i<samples.size();++i) {
        const auto& a=samples[i-1];const auto& b=samples[i];
        if(!a.ok||!b.ok||a.active!=b.active)continue;
        if(a.residual<=0 && b.residual>=0 && !(a.residual==0 && b.residual==0)) {
            // Adjacent brackets sharing one exactly zero sampled endpoint
            // describe the same candidate, not two different roots.
            if(bracket) {
                if((*bracket)[1]==a.t && a.residual==0 && bracket_active==a.active)continue;
                throw PurePSLocalAmbiguity("Pure P,S local search found multiple candidate brackets",out.requested_temperature_K,std::move(out.probes));
            }
            bracket=std::array<double,2>{a.t,b.t};
            bracket_active=a.active;
        }
    }
    if(!bracket) {
        const char* reason="Pure P,S local search found no candidate bracket";
        if(pa_alternate && std::all_of(samples.begin(),samples.end(),[](const Probe& p){return p.ok && p.residual>0;}))
            throw PurePSLocalBelowRange(reason,out.requested_temperature_K,std::move(out.probes));
        throw PurePSLocalFailure(reason,out.requested_temperature_K,std::move(out.probes));
    }
    request.minimum_K=(*bracket)[0];request.maximum_K=(*bracket)[1];
    out.local_temperature_K=*bracket;
    if(trace){trace->bracket_found=true;trace->bracket_K=*bracket;
        for(unsigned side=0;side<2;++side){auto it=std::find_if(samples.begin(),samples.end(),[&](const Probe& p){return p.t==(*bracket)[side];});if(it!=samples.end())for(const auto& name:it->active){auto& n=trace->phase_count[side];if(n<4){trace_text(trace->bracket_phases[side][n],name.c_str(),trace);++n;}else ++trace->phases_dropped[side];}}}
    bool inverse_alternate=false;
    try {
        if(trace)trace->inverse_started=true;
        if(testing::pure_ps_local_before_inverse_hook)testing::pure_ps_local_before_inverse_hook();
        out.result=solve_pure_ps_impl(request,data,recovery,&inverse_alternate);
        if(inverse_alternate && pa_alternate)*pa_alternate=true;
        std::set<std::string> final_active;
        for(const auto& amount:out.result.tp_result.amounts)
            if(amount.condensed && amount.moles>0)final_active.insert(amount.name);
        if(final_active!=bracket_active)throw std::runtime_error("Pure P,S local result changes active phases");
        if(trace)trace->inverse_completed=true;
    } catch(const CalculationCancelled&) {throw;}
      catch(const std::exception& e) {
        std::throw_with_nested(PurePSLocalFailure(std::string("Pure P,S local final inverse failed: ")+e.what(),out.requested_temperature_K,std::move(out.probes)));
    }
    out.result.warnings.push_back("Local P,S bracket found from sampled trusted probes; failed probes and unexamined intervals are not physical boundaries, and other roots and stability between samples are unverified.");
    if(inverse_alternate)out.result.warnings.push_back("A singular ideal TP probe was recomputed using the ordinary pure-phase TP solver on the same candidates.");
    request.budget->checkpoint();
    return out;
}
PurePSLocalResult solve_pure_ps_local(const PSRequest& request,const std::vector<Species>& data,LocalPSTrace* trace) {
    return solve_local(request,data,trace,nullptr);
}
PurePSLocalResult solve_pa_local(const PSRequest& request,const std::vector<Species>& data,LocalPSTrace* trace,bool& alternate) {
    return solve_local(request,data,trace,&alternate);
}
}
