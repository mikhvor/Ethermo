#include "nozzle_temperature.hpp"
#include "nozzle_frozen.hpp"
#include "mx_ps.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <set>
#include <iterator>
#include <type_traits>
#include <sstream>

namespace ethermo {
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
    std::set<double> starts{input.minimum_K};
    for(const auto& name:input.candidates) {
        check();
        const auto& row=find_species(data,name);
        for(const auto& fit:row.intervals) {
            if(fit.minimum_K>input.minimum_K && fit.minimum_K<=input.maximum_K)
                starts.insert(fit.minimum_K);
            // The final temperature of a species still belongs to it. When
            // two phases meet there, both are available at that point only.
            if(changing_species && fit.maximum_K>=input.minimum_K && fit.maximum_K<input.maximum_K &&
               !thermo_interval_at(row,std::nextafter(fit.maximum_K,input.maximum_K)))
                starts.insert(std::nextafter(fit.maximum_K,input.maximum_K));
        }
    }
    if constexpr(std::is_same_v<State,HPResult>)if(starts.size()==1)return solve(input,InverseDomain::interval);
    std::optional<State> selected;
    std::vector<Input> retry;
    bool all_above=true;
    std::array<double,2> interval{};
    for(auto it=starts.begin();it!=starts.end();++it) {
        check();
        auto q=input;
        q.minimum_K=*it;
        if(std::next(it)!=starts.end())
            q.maximum_K=std::nextafter(*std::next(it),q.minimum_K);
        std::optional<State> root;
        try {
            root=solve(q,q.minimum_K==q.maximum_K?InverseDomain::table_node:InverseDomain::interval);
        } catch(const CalculationCancelled&) {throw;}
          catch(const PSIntervalAboveTarget&) {continue;}
          catch(const InverseRootNotBracketed&) {all_above=false;continue;}
          catch(const std::runtime_error& failure) {
            all_above=false;
            check();
            std::ostringstream text;
            text<<"Frex "<<property<<". Участок "<<q.minimum_K<<"–"<<q.maximum_K
                <<" К проверен не полностью. "<<failure.what();
            if((dynamic_cast<const TPSingularError*>(&failure) || dynamic_cast<const PurePSAlternateFailure*>(&failure) ||
                dynamic_cast<const PSPhaseMismatch*>(&failure)) && q.minimum_K<q.maximum_K)
                retry.push_back(q);
            report.warn(text.str());
            continue;
        }
        check();
        if(selected) {
            const auto& a=selected->tp_result;
            const auto& b=root->tp_result;
            if(b.temperature_K!=q.minimum_K || std::nextafter(b.temperature_K,0.)!=a.temperature_K ||
               active_species(a)!=active_species(b)) {
                std::ostringstream reason;
                reason<<"Frex "<<property<<". Найдено несколько температур "
                      <<std::setprecision(17)<<a.temperature_K<<" и "<<b.temperature_K<<" К. Уточните границы.";
                throw std::runtime_error(reason.str());
            }
        }
        interval={q.minimum_K,q.maximum_K};
        selected=std::move(root);
    }
    check();
    if constexpr(std::is_same_v<State,PSResult>) {
        if(!selected && all_above)
            throw PSEntropyBelowRange("Frex P,S. Заданная энтропия ниже доступного диапазона.");
        // A singular endpoint or a phase change can hide a root. The local
        // solver brackets only consecutive verified probes with the
        // same active phases. Keep the warning for the rest of the band.
        if(!selected)for(auto it=retry.rbegin();it!=retry.rend();++it) {
            check();
            try {
                auto recovered=solve_pure_ps_local(*it,data);
                if(selected)throw std::runtime_error("Frex P,S. Найдено несколько температур. Уточните границы.");
                selected=std::move(recovered.result);
            } catch(const CalculationCancelled&) {throw;}
              catch(const PurePSLocalAmbiguity&) {throw;}
              catch(const PurePSLocalFailure&) {check();}
        }
    }
    if(!selected)throw InverseRootNotBracketed(std::string("Frex ")+property+
        ". На проверенных участках не найдено решение в заданных границах.");
    if constexpr(std::is_same_v<State,HPResult>) {
        selected->requested_temperature_bracket_K=std::array<double,2>{input.minimum_K,input.maximum_K};
        if(!selected->searched_temperature_bracket_K)selected->searched_temperature_bracket_K=interval;
    }
    return std::move(*selected);
}

// A short condensed fit can fall between consecutive pressure samples.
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
        samples.insert(t);
        samples.insert(std::nextafter(t,inlet.temperature_K));
        previous=t;
    }
    samples.insert(previous+(inlet.temperature_K-previous)/2);
    auto gas=path.chamber;
    gas.candidates.erase(std::remove_if(gas.candidates.begin(),gas.candidates.end(),
        [&](const auto& name){return find_species(data,name).condensed;}),gas.candidates.end());
    const double entropy=inlet.properties.entropy_J_per_K;
    for(double t:samples) {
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
                                  bool automatic_bounds,bool check_sound) {
    if(!path.budget || !select)throw std::runtime_error("Missing frozen throat verification context");
    const auto& exit=throat.exit.tp_result;
    const auto verify=[&](const Result& gas) {
        path.budget->checkpoint();
        auto q=path.chamber;
        q.temperature_K=gas.temperature_K;
        q.pressure_Pa=gas.pressure_Pa;
        q.candidates=select(q.temperature_K,q.temperature_K);
        const auto full=solve(q,data);
        for(const auto& item:full.amounts)
            if(item.condensed && (item.moles>0 || item.trace))
                throw std::runtime_error(std::string(q.pressure_Pa<exit.pressure_Pa ?
                    "Frex. В пробе скорости звука за горлом образуется " :
                    "Frex. В горле или на пути к нему образуется ")+item.name+
                    " при "+std::to_string(q.temperature_K)+" К. Газовое решение отклонено.");
        for(const auto& item:full.amounts) {
            if(item.condensed)continue;
            const auto match=std::find_if(gas.amounts.begin(),gas.amounts.end(),
                [&](const auto& a){return a.name==item.name;});
            if(match==gas.amounts.end() || match->trace!=item.trace ||
               !frozen_throat_amounts_match_for_test(item.moles,match->moles))
                throw std::runtime_error("Frex. Проверка фаз изменила количество "+item.name+".");
        }
        verify_nozzle_equilibrium(full,q,data,path.budget);
        const auto same=[](double a,double b) {
            return std::abs(a-b)<=1e-9*std::max({1.,std::abs(a),std::abs(b)});
        };
        if(!same(full.properties.enthalpy_J,gas.properties.enthalpy_J) ||
           !same(full.properties.entropy_J_per_K,gas.properties.entropy_J_per_K))
            throw std::runtime_error("Frex. После проверки фаз не совпадают энтальпия или энтропия.");
    };
    verify(throat.chamber);
    verify(exit);
    check_condensed_intervals(path,throat.chamber,exit,data,verify);
    const auto probe=[&](double pressure) {
        path.budget->checkpoint();
        path.exit_pressure_Pa=pressure;
        // A throat just above 1000 K may still have a colder
        // derivative sample outside the original pressure scan.
        try {verify(solve_nozzle(path,data).exit.tp_result);}
        catch(const PSEntropyBelowRange&) {
            if(!automatic_bounds || path.minimum_K!=1000)throw;
            path.budget->checkpoint();
            auto cold=path;
            cold.minimum_K=300;
            verify(solve_nozzle(cold,data).exit.tp_result);
            warn("Frex. Для проверки фаз вблизи горла поиск повторён от 300 К.");
        }
    };
    const double ratio=std::log(throat.chamber.pressure_Pa/exit.pressure_Pa);
    for(int i=1;i<10;++i)probe(exit.pressure_Pa*std::exp(ratio*i/10));
    // Include the local samples used for sound speed at the maximum.
    if(check_sound)for(double delta:{-.01,-.005,.005,.01})probe(exit.pressure_Pa*std::exp(delta));
}

HPResult FrozenSearch::chamber(const HPRequest& request,const std::vector<Species>& data,const Selection& select) {
    return search<HPResult>(*this,request,data,"P,I", [&](HPRequest q,InverseDomain domain) {
        if(select)q.candidates=select(q.minimum_K,q.maximum_K);
        return solve_hp_segment(q,data,domain);
    },bool(select));
}
PSResult FrozenSearch::equilibrium(const PSRequest& request,const std::vector<Species>& data) {
    return search<PSResult>(*this,request,data,"P,S", [&](const PSRequest& q,InverseDomain domain) {
        return solve_pure_ps_segment(q,data,domain);
    });
}
}
