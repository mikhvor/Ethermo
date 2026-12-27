#include "nozzle_temperature.hpp"
#include "flow_fixed.hpp"
#include "nozzle_frozen.hpp"
#include "mx_ps.hpp"
#include <algorithm>
#include <map>
#include <cmath>
#include <iomanip>
#include <set>
#include <iterator>
#include <type_traits>
#include <sstream>

namespace ethermo {
PSResult solve_fixed_nozzle_ps(PSRequest q,const std::vector<Species>& data,InverseDomain domain) {
    q.allow_condensed=true;
    q.refine_entropy=true;
    try {return solve_ps_segment(q,data,domain);}
    catch(const PSEntropyBelowRange& e) {throw PSIntervalAboveTarget(e.what());}
    catch(const InverseBracketError& e) {
        // Only a verified target miss can be skipped during a segmented search.
        if(e.endpoints && e.endpoints->lower_SI<e.endpoints->upper_SI &&
           e.endpoints->upper_SI<q.entropy_J_per_K)
            throw InverseRootNotBracketed(e.what());
        throw;
    }
}
void FrozenSearch::warn(std::string message) {
    if(std::find(warnings.begin(),warnings.end(),message)==warnings.end())
        warnings.push_back(std::move(message));
}

namespace {
std::set<std::string> active_species(const Result& state) {
    std::set<std::string> names;
    for(const auto& item:state.amounts)
        if(item.moles>0 || item.trace)names.insert(item.name);
    return names;
}

// NASA selects the upper polynomial at a shared endpoint. Do not
// interpolate across the jump, even when both endpoint residuals are small.
template<class State,class Input,class Solve>
State search(FrozenSearch& report,const Input& input,const std::vector<Species>& data,
             const char* property,Solve solve,bool changing_species=false) {
    const auto check=[&]{if(input.budget)input.budget->checkpoint();};
    check();
    // A band may start at an actual fit boundary or one floating-point
    // step beyond the last temperature of a species.
    enum class Start { boundary, after_end };
    std::map<double,Start> starts{{input.minimum_K,Start::boundary}};
    const auto* cooling=std::is_same_v<State,PSResult> ? report.edge_at(input.minimum_K) : nullptr;
    const auto& products=cooling ? cooling->candidates : input.candidates;
    for(const auto& name:detail::flow_products(products,input.fixed_species,data)) {
        check();
        const auto& row=find_species(data,name);
        for(const auto& fit:row.intervals) {
            if(fit.minimum_K>input.minimum_K && fit.minimum_K<=input.maximum_K)
                starts[fit.minimum_K]=Start::boundary;
            // The final temperature of a species still belongs to it. When
            // two phases meet there, both are available at that point only.
            if((changing_species || cooling) && fit.maximum_K>=input.minimum_K && fit.maximum_K<input.maximum_K &&
               !thermo_interval_at(row,std::nextafter(fit.maximum_K,input.maximum_K)))
                starts.try_emplace(std::nextafter(fit.maximum_K,input.maximum_K),Start::after_end);
        }
    }
    if constexpr(std::is_same_v<State,HPResult>)if(starts.size()==1)return solve(input,InverseDomain::interval);
    std::optional<State> selected;
    const auto ambiguity=[&](double a,double b) {
        std::ostringstream reason;
        reason<<report.mode_label<<" "<<property<<". Найдено несколько температур "
              <<std::setprecision(17)<<std::min(a,b)<<" и "<<std::max(a,b)<<" К. Уточните границы.";
        return std::runtime_error(reason.str());
    };
    std::vector<Input> retry;
    bool all_above=true,indeterminate=false;
    std::array<double,2> interval{};
    for(auto it=starts.begin();it!=starts.end();++it) {
        check();
        auto q=input;
        q.minimum_K=it->first;
        if(cooling)if(const auto* edge=report.edge_at(q.minimum_K))q.candidates=edge->candidates;
        if(std::next(it)!=starts.end())
            q.maximum_K=std::nextafter(std::next(it)->first,q.minimum_K);
        std::optional<State> root;
        try {
            root=solve(q,q.minimum_K==q.maximum_K?InverseDomain::table_node:InverseDomain::interval);
        } catch(const CalculationCancelled&) {throw;}
          catch(const PSIntervalAboveTarget&) {continue;}
          catch(const InverseRootNotBracketed&) {all_above=false;continue;}
          catch(const std::runtime_error& failure) {
            all_above=false;
            if(dynamic_cast<const MXPhaseIndeterminate*>(&failure))indeterminate=true;
            check();
            std::ostringstream text;
            text<<report.mode_label<<" "<<property<<". Участок "<<q.minimum_K<<"–"<<q.maximum_K
                <<" К проверен не полностью. "<<failure.what();
            if((dynamic_cast<const TPSingularError*>(&failure) || dynamic_cast<const PurePSAlternateFailure*>(&failure) ||
                dynamic_cast<const PSPhaseMismatch*>(&failure)) && q.minimum_K<q.maximum_K)
                retry.push_back(q);
            report.warn(text.str());
            continue;
        }
        check();
        if(selected) {
            const auto state=[](const State& result)->const Result& {
                if constexpr(std::is_same_v<State,UVResult> || std::is_same_v<State,VSResult>)
                    return result.tv_result;
                else return result.tp_result;
            };
            const auto& a=state(*selected);
            const auto& b=state(*root);
            if(b.temperature_K!=q.minimum_K || std::nextafter(b.temperature_K,0.)!=a.temperature_K ||
               active_species(a)!=active_species(b)) {
                throw ambiguity(a.temperature_K,b.temperature_K);
            }
            // Both solves succeeded with the same active species. At a
            // terminal fit keep the exact endpoint and its candidate list,
            // including the verified zero amount of the departing phase.
            if(changing_species && it->second==Start::after_end)continue;
        }
        interval={q.minimum_K,q.maximum_K};
        selected=std::move(root);
    }
    check();
    if constexpr(std::is_same_v<State,PSResult>) {
        if(!selected && all_above)
            throw PSEntropyBelowRange(std::string(report.mode_label)+" P,S. Заданная энтропия ниже доступного диапазона.");
        // A singular endpoint or a phase change can hide a root. The local
        // solver brackets only consecutive verified probes with the
        // same active phases. Keep the warning for the rest of the band.
        if(!changing_species && !selected && input.fixed_species.empty())for(auto it=retry.rbegin();it!=retry.rend();++it) {
            check();
            try {
                auto recovered=solve_pure_ps_local(*it,data);
                if(selected)throw ambiguity(selected->tp_result.temperature_K,recovered.result.tp_result.temperature_K);
                selected=std::move(recovered.result);
            } catch(const CalculationCancelled&) {throw;}
              catch(const PurePSLocalAmbiguity&) {throw;}
              catch(const PurePSLocalFailure&) {check();}
        }
    }
    if(!selected && indeterminate && report.allow_condensation)throw MXPhaseIndeterminate();
    if(!selected)throw InverseRootNotBracketed(std::string(report.mode_label)+" "+property+
        ". На проверенных участках не найдено решение в заданных границах.");
    if constexpr(std::is_same_v<State,HPResult>) {
        selected->requested_temperature_bracket_K=std::array<double,2>{input.minimum_K,input.maximum_K};
        if(!selected->searched_temperature_bracket_K)selected->searched_temperature_bracket_K=interval;
    }
    return std::move(*selected);
}

// A short condensed fit can fall between consecutive pressure samples.
// The gas can condense and evaporate again between two pressure samples.
// Track each inactive phase on its own fit. A parabolic minimum in ln(P)
// selects an extra full equilibrium check, never a phase decision.
using PhaseMargins=std::map<const Interval*,std::map<double,double>>;

std::set<double> phase_minima(const PhaseMargins& margins,const CalculationBudget& budget) {
    std::set<double> pressures;
    for(const auto& [fit,samples]:margins) {
        budget.checkpoint();
        if(samples.size()<3)continue;
        // Exact edges and their nextafter probes can map to effectively
        // the same pressure. Do not divide by their rounding noise.
        auto left=samples.begin(),middle=left;
        for(auto right=std::next(middle);right!=samples.end();++right) {
            const double h2=right->first-middle->first;
            if(h2<=1e-8)continue;
            if(left!=middle) {
                const double h1=middle->first-left->first;
                const double before=(middle->second-left->second)/h1;
                const double after=(right->second-middle->second)/h2;
                if(after>before) {
                    const double offset=-.5*(before*h2+after*h1)/(after-before);
                    if(offset>-h1 && offset<h2 && std::abs(offset)>1e-8)
                        pressures.insert(std::exp(middle->first+offset));
                }
            }
            left=middle;
            middle=right;
        }
    }
    return pressures;
}

// Locate each change of the available fits on the gas isentrope before
// comparing against the full equilibrium at that exact temperature.
template<class Verify>
void check_condensed_intervals(const NozzleRequest& path,const Result& inlet,const Result& exit,
                               const std::vector<Species>& data,const Verify& verify) {
    std::set<double> edges;
    const auto add=[&](double t) {
        if(t>exit.temperature_K && t<inlet.temperature_K)edges.insert(t);
    };
    for(const auto& row:data) {
        path.budget->checkpoint();
        if(!row.condensed || row.synthetic)continue;
        bool compatible=true;
        for(std::size_t e=0;e<element_count;++e)
            if(row.atoms[e]>0 && !path.chamber.element_moles[e])compatible=false;
        if(!compatible)continue;
        for(const auto& fit:row.intervals) {
            add(fit.minimum_K);
            add(fit.maximum_K);
        }
        for(const auto& fit:row.astra_point_fits)add(fit.minimum_K);
        for(double t:astra_transition_boundaries(row))add(t);
    }
    if(edges.empty())return;
    std::set<double> samples;
    double previous=exit.temperature_K;
    for(double t:edges) {
        path.budget->checkpoint();
        samples.insert(previous+(t-previous)/2);
        samples.insert(std::nextafter(t,previous));
        samples.insert(std::nextafter(t,inlet.temperature_K));
        previous=t;
    }
    samples.insert(previous+(inlet.temperature_K-previous)/2);
    auto gas=path.chamber;
    gas.candidates.erase(std::remove_if(gas.candidates.begin(),gas.candidates.end(),
        [&](const auto& name){return find_species(data,name).condensed;}),gas.candidates.end());
    const double entropy=inlet.properties.entropy_J_per_K;
    // Check exact table edges before nearby samples. A nonzero
    // condensate at the end of its data must not be reinterpreted as
    // continuous condensation below an otherwise valid gas throat.
    std::vector<double> ordered(edges.begin(),edges.end());
    for(double t:samples)if(!edges.count(t))ordered.push_back(t);
    for(double t:ordered) {
        if(t<=exit.temperature_K || t>=inlet.temperature_K)continue;
        gas.temperature_K=t;
        double low=exit.pressure_Pa,high=inlet.pressure_Pa;
        bool found=false;
        for(int i=0;i<64;++i) {
            path.budget->checkpoint();
            gas.pressure_Pa=low+(high-low)/2;
            const auto state=solve(gas,data);
            const double residual=state.properties.entropy_J_per_K-entropy;
            if(std::abs(residual)<=1e-10*std::max(1.,std::abs(entropy))) {
                verify_nozzle_equilibrium(state,gas,data,path.budget);
                verify(state);
                found=true;
                break;
            }
            if(gas.pressure_Pa==low || gas.pressure_Pa==high)break;
            if(residual>0)low=gas.pressure_Pa;
            else high=gas.pressure_Pa;
        }
        if(!found)throw std::runtime_error("Сопло. Не удалось проверить фазовый состав при "+
                                          std::to_string(t)+" К на изоэнтропе.");
    }
}
}

void FrozenSearch::check_gas_path(NozzleRequest path,const NozzleResult& throat,
                                  const std::vector<Species>& data,const Selection& select,
                                  bool automatic_bounds,bool check_sound,double* frozen_sound) {
    struct DownstreamCondensate final : std::runtime_error {using std::runtime_error::runtime_error;};
    if(!path.budget || !select)throw std::runtime_error("Missing frozen throat verification context");
    const auto& exit=throat.exit.tp_result;
    const std::string mode=mode_label;
    PhaseMargins margins;
    const auto verify=[&](const Result& gas) {
        path.budget->checkpoint();
        auto q=path.chamber;
        q.temperature_K=gas.temperature_K;
        q.pressure_Pa=gas.pressure_Pa;
        q.candidates=select(q.temperature_K,q.temperature_K);
        const auto full=solve(q,data);
        for(const auto& item:full.amounts)
            if(item.condensed && (item.moles>0 || item.trace)) {
                const auto phase=item.name+" при "+std::to_string(q.temperature_K)+" К. Газовое решение отклонено.";
                if(q.pressure_Pa<exit.pressure_Pa) {
                    const auto message=mode+". В пробе скорости звука за горлом образуется "+phase;
                    if(!frozen_sound)throw FrozenPathCondensate(message);
                    throw DownstreamCondensate(message);
                }
                const auto& row=find_species(data,item.name);
                const double t=q.temperature_K;
                if(frozen_sound && ((t<throat.chamber.temperature_K &&
                                     !thermo_interval_at(row,std::nextafter(t,throat.chamber.temperature_K))) ||
                                    (t>exit.temperature_K && !thermo_interval_at(row,std::nextafter(t,exit.temperature_K))))) {
                    std::ostringstream error;
                    error<<"Frex. На границе таблицы "<<item.name<<" при "<<std::setprecision(15)<<t
                         <<" К количество конденсата ненулевое. Путь от камеры до горла не подтверждён.";
                    throw std::runtime_error(error.str());
                }
                throw FrozenPathCondensate(mode+(check_sound ? ". В горле или на пути к нему образуется " :
                                                ". На пути к выходу образуется ")+phase);
            }
        for(const auto& item:full.amounts) {
            if(item.condensed) {
                if(item.inactive_phase_margin_rt) {
                    const auto& row=find_species(data,item.name);
                    if(const auto* fit=thermo_interval_at(row,q.temperature_K))
                        margins[fit].emplace(std::log(q.pressure_Pa),*item.inactive_phase_margin_rt);
                }
                continue;
            }
            const auto match=std::find_if(gas.amounts.begin(),gas.amounts.end(),
                [&](const auto& a){return a.name==item.name;});
            if(match==gas.amounts.end() || match->trace!=item.trace ||
               !frozen_throat_amounts_match_for_test(item.moles,match->moles))
                throw std::runtime_error(mode+". Проверка фаз изменила количество "+item.name+".");
        }
        verify_nozzle_equilibrium(full,q,data,path.budget);
        const auto same=[](double a,double b) {
            return std::abs(a-b)<=1e-9*std::max({1.,std::abs(a),std::abs(b)});
        };
        if(!same(full.properties.enthalpy_J,gas.properties.enthalpy_J) ||
           !same(full.properties.entropy_J_per_K,gas.properties.entropy_J_per_K))
            throw std::runtime_error(mode+". После проверки фаз не совпадают энтальпия или энтропия.");
    };
    verify(throat.chamber);
    if(!frozen_sound)verify(exit);
    check_condensed_intervals(path,throat.chamber,exit,data,verify);
    if(frozen_sound)verify(exit);
    const auto probe=[&](double pressure) {
        path.budget->checkpoint();
        path.exit_pressure_Pa=pressure;
        // A throat just above 1000 K may still have a colder
        // derivative sample outside the original pressure scan.
        NozzleResult sample;
        try {sample=solve_nozzle(path,data);}
        catch(const PSEntropyBelowRange&) {
            if(!automatic_bounds || path.minimum_K!=1000)throw;
            path.budget->checkpoint();
            auto cold=path;
            cold.minimum_K=300;
            sample=solve_nozzle(cold,data);
            warn("Frex. Для проверки фаз вблизи горла поиск повторён от 300 К.");
        }
        verify(sample.exit.tp_result);
        return sample;
    };
    const double ratio=std::log(throat.chamber.pressure_Pa/exit.pressure_Pa);
    for(int i=1;i<10;++i)probe(exit.pressure_Pa*std::exp(ratio*i/10));
    for(double pressure:phase_minima(margins,*path.budget))
        if(pressure>exit.pressure_Pa && pressure<throat.chamber.pressure_Pa)probe(pressure);
    if(!check_sound)return;
    const auto offset=[&](double delta){return probe(exit.pressure_Pa*std::exp(delta));};
    if(!frozen_sound) {
        for(double delta:{-.01,-.005,.005,.01})offset(delta);
        return;
    }
    // Only the low-pressure side can cross saturation after freezing.
    // Retry both estimates on a shorter gas-only interval. Never mask a
    // phase upstream of the maximum, a failed equilibrium or cancellation.
    for(double step=.01;;step/=2) {
        try {
            const double speed=detail::verify_throat_sound(throat,path.basis_kg,step,offset);
            if(step<.01)warn("Frex. За горлом возможна конденсация. Шаг проверки скорости звука по ln(P) уменьшен до "+
                std::to_string(step)+" и "+std::to_string(step/2)+". Обе оценки согласуются.");
            *frozen_sound=speed;
            return;
        } catch(const DownstreamCondensate&) {
            path.budget->checkpoint();
            if(step<1e-8)throw;
        }
    }
}

HPResult FrozenSearch::chamber(const HPRequest& request,const std::vector<Species>& data,const Selection& select) {
    return search<HPResult>(*this,request,data,"P,I", [&](HPRequest q,InverseDomain domain) {
        if(select)q.candidates=select(q.minimum_K,q.maximum_K);
        return solve_hp_segment(q,data,domain);
    },bool(select));
}
UVResult FrozenSearch::chamber(const UVRequest& request,const std::vector<Species>& data,const Selection& select) {
    UVVolumeProbes probes;
    auto result=search<UVResult>(*this,request,data,"V,U", [&](UVRequest q,InverseDomain domain) {
        q.candidates=select(q.minimum_K,q.maximum_K);
        return solve_uv_segment(q,data,domain,&probes);
    },true);
    probes.report(result);
    return result;
}
VSResult FrozenSearch::chamber(const VSRequest& request,const std::vector<Species>& data,const Selection& select) {
    return search<VSResult>(*this,request,data,"V,S", [&](VSRequest q,InverseDomain domain) {
        q.candidates=select(q.minimum_K,q.maximum_K);
        return solve_vs_segment(q,data,domain);
    },true);
}
PSResult FrozenSearch::chamber(const PSRequest& request,const std::vector<Species>& data,const Selection& select) {
    return search<PSResult>(*this,request,data,"P,S", [&](PSRequest q,InverseDomain domain) {
        q.candidates=select(q.minimum_K,q.maximum_K);
        return solve_fixed_nozzle_ps(q,data,domain);
    },true);
}
PSResult FrozenSearch::equilibrium(const PSRequest& request,const std::vector<Species>& data) {
    auto path=request;
    if(allow_condensation || narrow_phase_brackets)path.refine_entropy=true;
    return search<PSResult>(*this,path,data,"P,S", [&](const PSRequest& q,InverseDomain domain) {
        if(!q.fixed_species.empty())return solve_fixed_nozzle_ps(q,data,domain);
        auto bracket=q;
        for(int i=0;;++i) {
            try {return solve_pure_ps_segment(bracket,data,domain);}
            catch(const PSPhaseMismatch&) {
                if(!(allow_condensation || narrow_phase_brackets) || domain!=InverseDomain::interval || i>=48)throw;
                if(narrow_phase_brackets)warn(std::string(mode_label)+
                    ". В пробах P,S менялись активные фазы. Интервалы уточнены по равновесным состояниям. Проверены только участки до выбранных сечений.");
                if(q.budget)q.budget->checkpoint();
                // Probe the same full equilibrium at a node to narrow the
                // temperature bracket. If a probe falls on saturation, try
                // a nearby node. Only a verified interval can supply a root.
                for(double fraction:{.5,.375,.625,.25,.75}) {
                    const double t=bracket.minimum_K+(bracket.maximum_K-bracket.minimum_K)*fraction;
                    if(t==bracket.minimum_K || t==bracket.maximum_K)throw;
                    auto probe=bracket;
                    probe.minimum_K=probe.maximum_K=t;
                    try {
                        const auto mid=solve_pure_ps_segment(probe,data,InverseDomain::table_node);
                        if(mid.entropy_residual_J_per_K>0)bracket.maximum_K=t;
                        else bracket.minimum_K=t;
                    } catch(const PSIntervalAboveTarget&) {bracket.maximum_K=t;}
                      catch(const InverseRootNotBracketed&) {bracket.minimum_K=t;}
                      catch(const MXPhaseIndeterminate&) {if(fraction==.75)throw;continue;}
                    break;
                }
            }
        }
    });
}
}
