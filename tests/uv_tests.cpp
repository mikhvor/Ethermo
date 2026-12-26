#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
namespace {
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
void near(double a,double b,double tol,const char* m){if(!std::isfinite(a)||std::abs(a-b)>tol)throw std::runtime_error(m);}
template<class F> void reject(F f,const char* m){try{f();}catch(const std::exception&){return;}throw std::runtime_error(m);}
}
int main(){try{
    Interval range{500,1500,{}};range.coefficients[2]=2.5;
    Species h{"H",{0,1,0,0},false,{range},false,0,"controlled NASA9 fixture"};
    const std::vector<Species> ideal{h};
    {
        using Clock=CalculationBudget::Clock;const auto start=Clock::time_point{},deadline=start+std::chrono::seconds(1);
        UVRequest request{.1,1.5*gas_constant*1000,500,1500,{0,1,0,0},{"H"},false};
        const auto baseline=json(solve_uv(request,ideal));
        size_t nested_calls=0;CalculationBudget nested(deadline,[&]{++nested_calls;return start;});request.budget=&nested;
        check(json(solve_uv(request,ideal))==baseline,"UV budget changed normal result");
        size_t outer_calls=0;CalculationBudget outer(deadline,[&]{++outer_calls;return start;});request.budget=&outer;
        const auto external=solve_uv_with_evaluator(request,ideal,[&](double t){return solve(Request{t,0,request.element_moles,request.candidates,false,request.volume_m3},ideal);},200);
        check(json(external)==baseline && nested_calls>outer_calls+20,"UV did not propagate budget into TV");
        size_t timed_calls=0;CalculationBudget inner_deadline(deadline,[&]{return ++timed_calls>outer_calls+5?deadline:start;});request.budget=&inner_deadline;bool inner_caught=false;
        try {(void)solve_uv(request,ideal);}catch(const CalculationCancelled& e){inner_caught=e.reason()==CalculationCancelled::Reason::deadline;}
        check(inner_caught,"UV did not stop inside nested TV");
        CalculationBudget cancelled;cancelled.cancel();request.budget=&cancelled;bool caught=false;
        try {(void)solve_uv(request,ideal);}catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::cancelled;}
        check(caught,"UV entry cancellation not propagated");
        auto fake_now=start;CalculationBudget timeout(deadline,[&]{return fake_now;});request.budget=&timeout;int probes=0;caught=false;
        try {(void)solve_uv_with_evaluator(request,ideal,[&](double t){++probes;auto result=solve(Request{t,0,request.element_moles,request.candidates,false,request.volume_m3},ideal);fake_now=deadline;return result;},200);}
        catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::deadline;}
        check(caught && probes==1,"UV did not check deadline after callback");
        CalculationBudget interrupted;request.budget=&interrupted;probes=0;caught=false;
        try {(void)solve_uv_with_evaluator(request,ideal,[&](double)->Result {++probes;interrupted.cancel();throw std::runtime_error("cancelled callback");},200);}
        catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::cancelled;}
        check(caught && probes==1,"UV callback error swallowed cancellation");
        CalculationBudget unchanged;request.budget=&unchanged;bool preserved=false;
        try {(void)solve_uv_with_evaluator(request,ideal,[&](double)->Result {throw std::runtime_error("deliberate callback error");},200);}
        catch(const std::runtime_error& e){preserved=std::string(e.what())=="deliberate callback error";}
        check(preserved,"UV changed ordinary callback failure");
    }
    for(double factor:{1e-8,1.0,1e6}) {
        UVRequest r{0.1*factor,1.5*gas_constant*1000*factor,500,1500,{0,factor,0,0},{"H"},false};
        const auto result=solve_uv(r,ideal);
        near(result.tv_result.temperature_K,1000,1e-4,"ideal UV temperature");
        near(result.tv_result.pressure_Pa,gas_constant*1000/0.1,1e-3,"ideal UV pressure");
        near(result.tv_result.properties.ideal_gas_volume_m3,r.volume_m3,1e-9*r.volume_m3,"ideal UV volume");
        check(std::abs(result.internal_energy_residual_J)<=1.00001e-8*result.energy_scale_J,"ideal UV energy residual");
        check(!result.tv_result.ionized && json(result).find("\"internal_energy_residual_J\"")!=std::string::npos,"UV result metadata");
    }
    {
        // Independent TV/UV analytical case: H <=> H2 and fixed Ar.
        // At V=RT*/p0 the gas equilibrium is n(H)^2=n(H2), and
        // n(H)+2n(H2)=2. The controlled NASA9 polynomials give H=7.5RT.
        Interval molecular=range;molecular.coefficients[2]=5;
        Species h2{"H2",{0,2,0,0},false,{molecular},false,0,"controlled NASA9 fixture"};
        Species ar{"Ar",{},false,{range},false,0,"controlled NASA9 fixture"};ar.atoms[*element_index("Ar")]=1;
        const std::vector<Species> fixture{h,h2,ar};
        const double n=(std::sqrt(17.0)-1)/4, n2=n*n;
        const double v=gas_constant*1000/standard_pressure;
        UVRequest fixed{v,(6.5-n-n2)*gas_constant*1000,500,1500,{0,2,0,0},{"H","H2"},false};
        fixed.element_moles[*element_index("Ar")]=1;fixed.fixed_species={{"Ar",1}};
        const auto result=solve_uv(fixed,fixture);
        const auto amount=[&](const std::string& name){for(const auto& a:result.tv_result.amounts)if(a.name==name)return a.moles;throw std::runtime_error("Missing fixed UV species: "+name);};
        near(result.tv_result.temperature_K,1000,1e-4,"fixed UV temperature");
        near(amount("H"),n,1e-8,"fixed UV H");near(amount("H2"),n2,1e-8,"fixed UV H2");
        near(amount("Ar"),1,0,"fixed UV Ar outside candidates");
        near(result.tv_result.pressure_Pa,(1+n+n2)*standard_pressure,1e-3,"fixed UV pressure dilution");
        check(std::abs(result.internal_energy_residual_J)<=1.00001e-8*result.energy_scale_J && result.tv_result.max_kkt_residual<1e-8,"fixed UV energy and KKT");
        auto full=fixed;full.candidates.clear();full.fixed_species.push_back({"H2",1});
        full.internal_energy_J=5.5*gas_constant*1000; // H=7.5 RT, pV=2 RT.
        const auto all=solve_uv(full,fixture);
        near(all.tv_result.temperature_K,1000,1e-4,"fully fixed UV temperature");
        near(all.tv_result.pressure_Pa,2*standard_pressure,1e-3,"fully fixed UV pressure");
        check(all.tv_result.amounts.size()==2 && std::abs(all.internal_energy_residual_J)<=1.00001e-8*all.energy_scale_J,
              "fully fixed UV energy or composition");
        for(const auto& a:all.tv_result.amounts)check((a.name=="Ar" || a.name=="H2") && a.moles==1,"fully fixed UV amount");
        auto partial=fixed;partial.candidates.clear();
        reject([&]{solve_uv(partial,fixture);},"UV accepted free atoms without candidates");
        auto condensed=fixture;condensed[1].condensed=true;
        reject([&]{solve_uv(full,condensed);},"fully fixed UV accepted condensate");
        auto gas_volume=full;
        gas_volume.allow_fixed_condensate_volume=true;
        gas_volume.internal_energy_J=6.5*gas_constant*1000; // H=7.5 RT, only Ar contributes to pV.
        const auto mixed=solve_uv(gas_volume,condensed);
        near(mixed.tv_result.temperature_K,1000,1e-4,"fully fixed UV gas and condensate temperature");
        near(mixed.tv_result.pressure_Pa,standard_pressure,1e-3,"fully fixed UV gas pressure");
        check(mixed.tv_result.gas_only_condensed_volume_ignored &&
              std::abs(mixed.internal_energy_residual_J)<=1.00001e-8*mixed.energy_scale_J &&
              std::any_of(mixed.warnings.begin(),mixed.warnings.end(),[](const auto& w){return w.find("volume is neglected")!=std::string::npos;}),
              "fully fixed UV condensate volume model or energy");
        {
            reject([&]{solve_uv_segment(gas_volume,condensed,InverseDomain::table_node);},"UV node accepted an interval");
            auto node=gas_volume;node.minimum_K=node.maximum_K=1000;
            auto table=condensed;
            auto& solid=table[1];solid.intervals.front().minimum_K=1000;
            auto point=solid.intervals.front();point.maximum_K=1000;point.coefficients[7]=100;
            solid.astra_point_fits={point};
            // Only the tabulated point adds 100 R to the energy of the fixed solid.
            node.internal_energy_J+=100*gas_constant;
            const auto at_node=solve_uv_segment(node,table,InverseDomain::table_node);
            check(at_node.tv_result.temperature_K==1000 && at_node.temperature_bracket_K==std::array<double,2>{1000,1000} &&
                  at_node.uv_iterations==0 && std::abs(at_node.internal_energy_residual_J)<=1.00001e-8*at_node.energy_scale_J &&
                  at_node.tv_result.gas_only_condensed_volume_ignored,"UV fixed condensate table node");
            reject([&]{solve_uv(node,table);},"ordinary UV accepted a zero-width interval");
            reject([&]{solve_uv_segment(node,table,InverseDomain::interval);},"UV interval accepted a node");
            bool probed=false;
            reject([&]{solve_uv_with_evaluator(node,table,[&](double){probed=true;return Result{};},200);},"UV evaluator accepted a node");
            check(!probed,"UV evaluated a zero-width interval");
            node.internal_energy_J=gas_volume.internal_energy_J;
            bool missed=false;
            try {solve_uv_segment(node,table,InverseDomain::table_node);}
            catch(const InverseRootNotBracketed& e) {
                missed=e.endpoints && e.endpoints->lower_K==1000 && e.endpoints->upper_K==1000 &&
                       e.endpoints->lower_SI==e.endpoints->upper_SI && e.endpoints->lower_SI>node.internal_energy_J;
            }
            check(missed,"UV did not report a verified table node miss");
        }
        auto without_gas=gas_volume;
        without_gas.fixed_species={{"H2",1}};
        without_gas.element_moles[*element_index("Ar")]=0;
        reject([&]{solve_uv(without_gas,condensed);},"fully fixed UV accepted only condensate");
        auto missing_solid=condensed;
        missing_solid[1].intervals.front().minimum_K=600;
        reject([&]{solve_uv(gas_volume,missing_solid);},"UV missed fixed condensate range gap");
        auto bad=fixed;bad.fixed_species={{"Ar",2}};reject([&]{solve_uv(bad,fixture);},"UV fixed exceeds balance");
        bad=fixed;bad.fixed_species={{"Ar",1},{"Ar",1}};reject([&]{solve_uv(bad,fixture);},"UV duplicate fixed");
        bad=fixed;bad.fixed_species={{"Ar",-1}};reject([&]{solve_uv(bad,fixture);},"UV negative fixed");
        auto short_data=fixture;short_data[2].intervals[0].minimum_K=600;
        reject([&]{solve_uv(fixed,short_data);},"UV ignored fixed data range outside candidates");
        reject([&]{solve_uv(full,short_data);},"fully fixed UV ignored missing data");
        Species arh{"ArH",{},false,{range},false,0,"controlled NASA9 fixture"};
        arh.atoms[*element_index("Ar")]=1;arh.atoms[*element_index("H")]=1;
        auto incompatible_data=fixture;incompatible_data.push_back(arh);
        auto incompatible=fixed;incompatible.candidates.push_back("ArH");
        reject([&]{solve_uv_with_evaluator(incompatible,incompatible_data,[&](double t){
            Request q{t,0,incompatible.element_moles,incompatible.candidates,false,incompatible.volume_m3};q.fixed_species=incompatible.fixed_species;
            auto state=solve(q,incompatible_data);state.amounts.push_back({"ArH",false,1e-15});return state;
        },200);},"UV accepted species incompatible with exhausted fixed element");
        for(int corrupt=0;corrupt<2;++corrupt) {
            int calls=0;
            reject([&]{solve_uv_with_evaluator(fixed,fixture,[&](double t){
                Request q{t,0,fixed.element_moles,fixed.candidates,false,fixed.volume_m3};q.fixed_species=fixed.fixed_species;
                auto state=solve(q,fixture);if(++calls==3) {
                    if(corrupt==0)for(auto& x:state.amounts)if(x.name=="Ar")x.moles=.5;
                    if(corrupt==1)state.amounts.erase(std::remove_if(state.amounts.begin(),state.amounts.end(),[](const Amount& x){return x.name=="Ar";}),state.amounts.end());
                }return state;
            },200);},"UV accepted corrupt fixed amount in inner TV");
            check(calls==3,"UV fixed corruption was not reached");
        }
        // Independent Cantera 3.2 VCS / analytical ionized UV case:
        // H <=> H+ + e-, fixed Ar, n(H+)^2=n(H) at V=RT*/p0.
        Interval ip=range,ep=range;ip.coefficients[2]=1;ep.coefficients[2]=1.5;
        Species hplus{"H+",{0,1,0,0},false,{ip},false,0,"controlled NASA9 fixture",1};
        Species electron{"e-",{},false,{ep},false,0,"controlled NASA9 fixture",-1};
        const std::vector<Species> ion_fixture{h,hplus,electron,ar};
        const double alpha=(std::sqrt(5.0)-1)/2;
        UVRequest ion_fixed{v,(3-alpha)*gas_constant*1000,500,1500,{0,1,0,0},{"H","H+","e-"},true};
        ion_fixed.element_moles[*element_index("Ar")]=1;ion_fixed.fixed_species={{"Ar",1}};
        const auto ion_result=solve_uv(ion_fixed,ion_fixture);
        const auto ion_amount=[&](const std::string& name){for(const auto& a:ion_result.tv_result.amounts)if(a.name==name)return a.moles;throw std::runtime_error("Missing ion UV species: "+name);};
        near(ion_result.tv_result.temperature_K,1000,1e-4,"analytical ionized fixed UV temperature");
        near(ion_result.tv_result.pressure_Pa,(2+alpha)*standard_pressure,1e-3,"analytical ionized fixed UV pressure");
        near(ion_amount("H"),1-alpha,1e-8,"analytical ionized fixed UV H");
        near(ion_amount("H+"),alpha,1e-8,"analytical ionized fixed UV H+");
        near(ion_amount("e-"),alpha,1e-8,"analytical ionized fixed UV electron");
        check(ion_amount("Ar")==1 && std::abs(ion_result.tv_result.charge_residual_mol)<1e-9,"analytical ionized UV fixed and charge");
        // Fixed H+ or e- outside candidates: n(H)=.75, n(H+)=n(e-)=.25.
        Species eq_ion{"H+",{0,1,0,0},false,{range},false,0,"controlled NASA9 fixture",1};
        Species eq_e{"e-",{},false,{range},false,0,"controlled NASA9 fixture",-1};
        const std::vector<Species> charged_data{h,eq_ion,eq_e};
        UVRequest fixed_pair{v,3*gas_constant*1000,500,1500,{0,1,0,0},{},true,{{"H+",1},{"e-",1}}};
        const auto pair=solve_uv(fixed_pair,charged_data).tv_result;
        near(pair.temperature_K,1000,1e-4,"fully fixed charged UV temperature");
        check(pair.charge_residual_mol==0 && pair.amounts.size()==2,"fully fixed UV charge balance");
        fixed_pair.fixed_species.back().second=std::nextafter(1.,0.);
        reject([&]{solve_uv(fixed_pair,charged_data);},"fully fixed UV accepted residual charge");
        for(bool fix_e:{false,true}) {
            Request tv{1000,0,{0,1,0,0},fix_e?std::vector<std::string>{"H","H+"}:std::vector<std::string>{"H","e-"},true,v};
            tv.fixed_species={{fix_e?"e-":"H+",.25}};
            const auto reference=solve(tv,charged_data);
            UVRequest uv{v,1.875*gas_constant*1000,500,1500,tv.element_moles,tv.candidates,true};uv.fixed_species=tv.fixed_species;
            const auto result=solve_uv(uv,charged_data);
            near(result.tv_result.temperature_K,1000,1e-4,"charged fixed UV temperature");
            near(result.tv_result.pressure_Pa,1.25*standard_pressure,1e-3,"charged fixed UV pressure");
            near(result.tv_result.properties.enthalpy_J,reference.properties.enthalpy_J,1e-4,"charged fixed UV enthalpy");
            for(const auto& item:result.tv_result.amounts)near(item.moles,item.name=="H"?.75:.25,1e-9,"charged fixed UV amount");
            check(result.tv_result.amounts.size()==3 && std::abs(result.tv_result.charge_residual_mol)<1e-10 && result.tv_result.max_kkt_residual<1e-8,"charged fixed UV balance");
            auto neutral=uv;neutral.ionized=false;reject([&]{solve_uv(neutral,charged_data);},"neutral UV accepted charged FIX");
            auto short_fixed=charged_data;for(auto& species:short_fixed)if(species.name==tv.fixed_species[0].first)species.intervals[0].minimum_K=600;
            reject([&]{solve_uv(uv,short_fixed);},"UV ignored charged FIX data range outside candidates");
            int calls=0;reject([&]{solve_uv_with_evaluator(uv,charged_data,[&](double t){auto trial=tv;trial.temperature_K=t;auto state=solve(trial,charged_data);if(++calls==2)for(auto& a:state.amounts)if(a.name==tv.fixed_species[0].first)a.moles=.2;return state;},200);},"UV accepted altered charged FIX on probe");
            check(calls==2,"charged UV corruption probe not reached");
        }
        UVRequest insufficient{v,0,500,1500,{0,1,0,0},{"H","H+"},true};insufficient.fixed_species={{"e-",2}};
        reject([&]{solve_uv(insufficient,charged_data);},"UV accepted uncompensatable fixed electron");
        Species cgas{"C",{1,0,0,0},false,{range},false,0,"fixture"};
        Interval solid_range=range;solid_range.coefficients[8]=10;
        Species csolid{"C(s)",{1,0,0,0},true,{solid_range},false,0,"fixture"};
        auto phase_data=charged_data;phase_data.push_back(cgas);phase_data.push_back(csolid);
        Request phase_tv{1000,0,{.5,1,0,0},{"H","e-","C","C(s)"},true,v};phase_tv.fixed_species={{"H+",.25}};
        const auto phase_reference=solve(phase_tv,phase_data);
        UVRequest phase_uv{v,phase_reference.properties.enthalpy_J-phase_reference.pressure_Pa*v,500,1500,phase_tv.element_moles,phase_tv.candidates,true};phase_uv.fixed_species=phase_tv.fixed_species;
        const auto phase_result=solve_uv(phase_uv,phase_data);
        near(phase_result.tv_result.temperature_K,1000,1e-4,"charged fixed UV phase temperature");
        check(std::any_of(phase_result.tv_result.amounts.begin(),phase_result.tv_result.amounts.end(),[](const Amount& a){return a.name=="C(s)" && a.moles>.49;}) &&
              std::any_of(phase_result.warnings.begin(),phase_result.warnings.end(),[](const std::string& w){return w.find("Condensed phase volume is neglected")!=std::string::npos;}),"charged fixed UV lost condensed phase warning");
        Interval pc=range,nc=range;pc.coefficients[8]=-25;nc.coefficients[8]=-50;
        Species h2p{"H2+",{0,2,0,0},false,{pc},false,0,"fixture",1},hm{"H-",{0,1,0,0},false,{nc},false,0,"fixture",-1};
        auto trace_data=charged_data;trace_data.push_back(h2p);trace_data.push_back(hm);
        Request trace{1000,0,{0,2.25,0,0},{"H","H2+","H-"},true,v};trace.fixed_species={{"H+",.25},{"e-",.25}};
        const auto trace_ref=solve(trace,trace_data);
        UVRequest trace_uv{v,trace_ref.properties.enthalpy_J-trace_ref.pressure_Pa*v,900,1100,trace.element_moles,trace.candidates,true};trace_uv.fixed_species=trace.fixed_species;
        int calls=0;bool rejected_trace=false;
        try {solve_uv_with_evaluator(trace_uv,trace_data,[&](double t){auto trial=trace;trial.temperature_K=t;auto state=solve(trial,trace_data);++calls;for(auto& a:state.amounts)if(a.name=="H2+")a.moles*=1000;return state;},200);}
        catch(const std::runtime_error& ex){rejected_trace=std::string(ex.what()).find("residual charge failed relative verification")!=std::string::npos;}
        check(calls==1 && rejected_trace,"UV accepted hidden trace charge imbalance");
    }
    UVRequest r{.1,1.5*gas_constant*1000,500,1500,{0,1,0,0},{"H"},false};
    auto invalid=r;invalid.volume_m3=0;reject([&]{solve_uv(invalid,ideal);},"zero volume accepted");
    invalid=r;invalid.volume_m3=std::numeric_limits<double>::quiet_NaN();reject([&]{solve_uv(invalid,ideal);},"NaN volume accepted");
    invalid=r;invalid.internal_energy_J=1e15;
    bool interval_miss=false;
    try {solve_uv(invalid,ideal);}
    catch(const InverseRootNotBracketed& e) {interval_miss=e.endpoints && e.endpoints->upper_SI<invalid.internal_energy_J;}
    check(interval_miss,"UV did not report a verified interval miss");
    invalid=r;invalid.maximum_K=1600;reject([&]{solve_uv(invalid,ideal);},"uncovered NASA range accepted");
    auto jump=h;auto first=range,second=range;first.maximum_K=1000;second.minimum_K=1000;second.coefficients[7]=100;
    jump.intervals={first,second};reject([&]{solve_uv(r,{jump});},"discontinuous NASA enthalpy accepted");
    auto jump_lower=r;jump_lower.minimum_K=1000;
    const auto ref=solve(Request{1200,0,r.element_moles,r.candidates,false,r.volume_m3},{jump});
    jump_lower.internal_energy_J=ref.properties.enthalpy_J-ref.pressure_Pa*r.volume_m3;
    near(solve_uv(jump_lower,{jump}).tv_result.temperature_K,1200,0.001,"UV uses upper interval at lower bracket boundary");
    auto jump_end=jump_lower;jump_end.minimum_K=500;jump_end.maximum_K=1000;
    reject([&]{solve_uv(jump_end,{jump});},"UV accepted discontinuity at upper boundary");
    auto jump_inside=jump_lower;jump_inside.minimum_K=std::nextafter(1000.0,0.0);
    reject([&]{solve_uv(jump_inside,{jump});},"UV accepted discontinuity immediately inside bracket");
    auto reversed=jump;std::reverse(reversed.intervals.begin(),reversed.intervals.end());
    reject([&]{solve_uv(jump_lower,{reversed});},"UV accepted lower polynomial selected at bracket start");
    auto reversed_end=jump_end;
    const auto end_ref=solve(Request{750,0,r.element_moles,r.candidates,false,r.volume_m3},{reversed});
    reversed_end.internal_energy_J=end_ref.properties.enthalpy_J-end_ref.pressure_Pa*r.volume_m3;
    near(solve_uv(reversed_end,{reversed}).tv_result.temperature_K,750,0.001,"UV uses lower interval at upper boundary");
    reject([&]{solve_uv(r,{reversed});},"UV accepted reversed interval discontinuity inside bracket");
    auto entropy_jump=jump;entropy_jump.intervals[1].coefficients[7]=0;entropy_jump.intervals[1].coefficients[8]=100;
    reject([&]{solve_uv(jump_end,{entropy_jump});},"UV accepted entropy jump at upper boundary");
    std::reverse(entropy_jump.intervals.begin(),entropy_jump.intervals.end());
    near(solve_uv(reversed_end,{entropy_jump}).tv_result.temperature_K,750,0.001,"UV lower interval entropy at upper boundary");
    reject([&]{solve_uv_with_evaluator(r,ideal,[&](double t){return solve(Request{t,0,r.element_moles,r.candidates,false,r.volume_m3},ideal);},0);},"UV iteration limit ignored");
    // Every internal TV state must be validated, not just the final one.
    for(int corrupt=0;corrupt<5;++corrupt) {
        int calls=0;
        reject([&]{solve_uv_with_evaluator(r,ideal,[&](double t){
            auto state=solve(Request{t,0,r.element_moles,r.candidates,false,r.volume_m3},ideal);
            if(++calls==3) {
                if(corrupt==0)state.max_kkt_residual=1;
                if(corrupt==1)state.pressure_Pa*=2;
                if(corrupt==2)state.properties.ideal_gas_volume_m3*=2;
                if(corrupt==3)state.amounts[0].moles*=2;
                if(corrupt==4)state.properties.enthalpy_J+=10000;
            }
            return state;
        },200);},"invalid inner TV result accepted");
        check(calls==3,"inner-TV corruption was not reached");
    }
    const auto& d=nasa_species();
    Request ion_tp{4000,10000,{0,0,2,0},{"O","O2","O+","O-","O2+","O2-","e-"},true};
    const auto reference=solve(ion_tp,d);
    UVRequest ion_uv{reference.properties.ideal_gas_volume_m3,
        reference.properties.enthalpy_J-reference.pressure_Pa*reference.properties.ideal_gas_volume_m3,
        3500,4500,ion_tp.element_moles,ion_tp.candidates,true};
    const auto ion=solve_uv(ion_uv,d);
    near(ion.tv_result.temperature_K,4000,0.01,"ionized UV temperature");
    check(ion.tv_result.ionized && std::abs(ion.tv_result.charge_residual_mol)<1e-9,"ionized UV charge balance");
    auto ion_fixed_tp=ion_tp;ion_fixed_tp.element_moles[*element_index("Ar")]=1;ion_fixed_tp.fixed_species={{"Ar",1}};
    const auto ion_fixed_ref=solve(ion_fixed_tp,d);
    UVRequest ion_fixed{ion_fixed_ref.properties.ideal_gas_volume_m3,
        ion_fixed_ref.properties.enthalpy_J-ion_fixed_ref.pressure_Pa*ion_fixed_ref.properties.ideal_gas_volume_m3,
        3500,4500,ion_fixed_tp.element_moles,ion_fixed_tp.candidates,true};
    ion_fixed.fixed_species={{"Ar",1}};
    const auto fixed_ion_result=solve_uv(ion_fixed,d);
    near(fixed_ion_result.tv_result.temperature_K,4000,.01,"ionized UV fixed temperature");
    check(fixed_ion_result.tv_result.ionized && std::abs(fixed_ion_result.tv_result.charge_residual_mol)<1e-9 &&
          std::any_of(fixed_ion_result.tv_result.amounts.begin(),fixed_ion_result.tv_result.amounts.end(),[](const Amount& a){return a.name=="Ar"&&a.moles==1;}),"ionized UV fixed amount and charge");
    auto no_e=ion_uv;no_e.candidates.erase(std::remove(no_e.candidates.begin(),no_e.candidates.end(),"e-"),no_e.candidates.end());
    reject([&]{solve_uv(no_e,d);},"ionized UV without electron accepted");
    auto neutral=ion_uv;neutral.ionized=false;reject([&]{solve_uv(neutral,d);},"neutral UV accepted ions");
    auto out_of_range=ion_uv;out_of_range.maximum_K=6500;reject([&]{solve_uv(out_of_range,d);},"UV accepted partially covered ion range");
    Request soot_tp{1800,100000,{1,4,0,0},{"CH4","H2","H","C(gr)"}};
    const auto soot=solve(soot_tp,d);const double volume=soot.properties.ideal_gas_volume_m3;
    UVRequest soot_uv{volume,soot.properties.enthalpy_J-soot.pressure_Pa*volume,1700,1900,soot_tp.element_moles,soot_tp.candidates,false};
    const auto soot_result=solve_uv(soot_uv,d);
    near(soot_result.tv_result.temperature_K,1800,0.01,"UV with graphite temperature");
    check(std::any_of(soot_result.warnings.begin(),soot_result.warnings.end(),[](const std::string& w){return w.find("volume is neglected")!=std::string::npos;}),"condensed volume approximation warning missing");
    std::cout<<"UV energy, volume, charge and errors: PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
