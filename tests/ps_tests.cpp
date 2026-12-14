#include "ps.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace ethermo;
namespace {
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
template<class F> void reject(F f){bool caught=false;try{f();}catch(const std::runtime_error&){caught=true;}require(caught,"invalid P,S accepted");}
template<class F> void reject_with(F f,const char* expected){try{f();}catch(const std::runtime_error& e){if(std::string(e.what()).find(expected)!=std::string::npos)return;throw std::runtime_error(std::string("unexpected rejection: ")+e.what());}throw std::runtime_error(std::string("expected rejection: ")+expected);}
void pure_element() {
    // Strongly bound condensed phase across the full bracket. The extensive
    // entropy is n*2.5*R*ln(T), independent of gas pressure or dilution.
    Interval fit{500,1500,{}};
    fit.coefficients[2]=2.5;
    ElementVector atoms{};atoms[*element_index("Ag")]=1;
    Species gas{"Ag",atoms,false,{fit},false,0,"fixture"};
    fit.coefficients[7]=-20000;
    Species solid{"Ag(c)",atoms,true,{fit},false,0,"fixture"};
    const std::vector<Species> catalog{gas,solid};
    PSRequest p{standard_pressure,5*gas_constant*std::log(900.),500,1500,{},{"Ag","Ag(c)"},false};
    p.element_moles[*element_index("Ag")]=2;
    reject([&]{solve_ps(p,catalog);});
    p.allow_condensed=true;
    auto answer=solve_ps(p,catalog);
    require(std::abs(answer.tp_result.temperature_K-900)<.001,"P,S incorrect solid temperature");
    require(answer.tp_result.properties.ideal_gas_volume_m3==0 && !answer.warnings.empty(),"P,S pure phase volume");
    const auto probe=[&](double t){return solve(Request{t,p.pressure_Pa,p.element_moles,p.candidates,false},catalog);};
    // No implicit zero-volume exception for invalid states or other models.
    reject_with([&]{solve_ps_with_evaluator(p,catalog,[&](double t){
        auto v=probe(t);v.properties.entropy_J_per_K+=10;return v;
    },200);},"entropy verification failed");
    reject([&]{solve_ps_with_evaluator(p,catalog,[&](double t){
        auto v=probe(t);v.properties.ideal_gas_volume_m3=1e-20;return v;
    },200);});
    reject([&]{solve_ps_with_evaluator(p,catalog,[&](double t){
        auto v=probe(t);v.ideal_solution_model=true;return v;
    },200);});
    reject([&]{solve_ps_with_evaluator(p,catalog,[&](double t){
        auto v=probe(t);v.amounts.erase(v.amounts.begin());return v;
    },200);});
    auto fixed=p;fixed.fixed_species={{"Ag(c)",2}};
    reject([&]{solve_ps_with_evaluator(fixed,catalog,probe,200);});
    auto second=solid;second.name="Ag(s)";
    auto coexist=p;coexist.candidates.push_back(second.name);
    reject([&]{solve_ps_with_evaluator(coexist,{gas,solid,second},[&](double t){
        auto v=probe(t);v.amounts.back().moles=1;v.amounts.push_back({second.name,true,1});return v;
    },200);});

    // Two independent pure phases are valid. Splitting the silver between
    // identical phases preserves every balance but makes the amounts ambiguous.
    auto ar=gas;ar.name="Ar";ar.atoms={};ar.atoms[*element_index("Ar")]=1;
    auto ar_solid=solid;ar_solid.name="Ar(c)";ar_solid.atoms=ar.atoms;
    const std::vector<Species> pair{gas,solid,ar,ar_solid};
    auto mixed=p;mixed.element_moles[*element_index("Ar")]=1;
    mixed.candidates={"Ag","Ag(c)","Ar","Ar(c)"};
    mixed.entropy_J_per_K=7.5*gas_constant*std::log(900.);
    const auto both=[&](double t){return solve(Request{t,mixed.pressure_Pa,mixed.element_moles,mixed.candidates,false},pair);};
    const auto recovered=solve_ps_with_evaluator(mixed,pair,both,200);
    require(std::abs(recovered.tp_result.temperature_K-900)<.001 &&
            recovered.tp_result.properties.ideal_gas_volume_m3==0,"P,S independent condensates rejected");
    auto duplicate=mixed;duplicate.candidates.push_back(second.name);
    reject([&]{solve_ps_with_evaluator(duplicate,{gas,solid,ar,ar_solid,second},[&](double t){
        auto v=both(t);
        for(auto& a:v.amounts)if(a.name==solid.name)a.moles=1;
        v.amounts.push_back({second.name,true,1});return v;
    },200);});
}
void ionized_graphite() {
    const auto& data=nasa_species();
    const double s=nasa_properties(find_species(data,"C(gr)"),2000).s_J_mol_K;
    PSRequest p{standard_pressure,s,1800,2200,{1},{"C","C+","e-","C(gr)"},true};
    p.allow_condensed=true;
    const auto probe=[&](double t){return solve(Request{t,p.pressure_Pa,p.element_moles,p.candidates,true},data);};
    const auto answer=solve_ps_with_evaluator(p,data,probe,200);
    require(std::abs(answer.tp_result.temperature_K-2000)<.001,"ionized graphite P,S temperature");
    require(answer.tp_result.ionized && answer.tp_result.properties.ideal_gas_volume_m3==0,"ionized graphite P,S phase");
    reject([&]{solve_ps_with_evaluator(p,data,[&](double t){
        auto v=probe(t);v.charge_residual_mol=1e-14;return v;
    },200);});
    reject([&]{solve_ps_with_evaluator(p,data,[&](double t){
        auto v=probe(t);auto& a=v.amounts;
        a.erase(std::remove_if(a.begin(),a.end(),[](const Amount& x){return x.name=="e-";}),a.end());return v;
    },200);});
}
void run() {
    pure_element();
    ionized_graphite();
    const auto& data=nasa_species();
    Request tp{2000,200000,{}, {"H2","O2","H2O","H","O","OH"},false};tp.element_moles[1]=4;tp.element_moles[2]=2;
    auto expected=solve(tp,data);
    PSRequest ps;ps.pressure_Pa=tp.pressure_Pa;ps.entropy_J_per_K=expected.properties.entropy_J_per_K;ps.minimum_K=1500;ps.maximum_K=2500;ps.element_moles=tp.element_moles;ps.candidates=tp.candidates;
    auto got=solve_ps(ps,data);require(std::abs(got.tp_result.temperature_K-2000)<.01,"P,S temperature differs");
    require(std::abs(got.entropy_residual_J_per_K)<1e-5,"P,S residual differs");
    ps.entropy_J_per_K=solve(Request{1500,200000,tp.element_moles,tp.candidates,false},data).properties.entropy_J_per_K;
    got=solve_ps(ps,data);require(got.tp_result.temperature_K==1500,"P,S lower endpoint");
    ps.entropy_J_per_K=-1e9;reject([&]{solve_ps(ps,data);});
    ps.entropy_J_per_K=expected.properties.entropy_J_per_K;ps.candidates.push_back("H2");reject([&]{solve_ps(ps,data);});ps.candidates.pop_back();
    ps.minimum_K=500;ps.maximum_K=7000;reject([&]{solve_ps(ps,data);});
    ps.minimum_K=1500;ps.maximum_K=2500;
    Request fixed=tp;fixed.fixed_species={{"H2",.1}};expected=solve(fixed,data);
    ps.fixed_species=fixed.fixed_species;ps.entropy_J_per_K=expected.properties.entropy_J_per_K;got=solve_ps(ps,data);
    require(std::abs(got.tp_result.temperature_K-2000)<.01,"P,S fixed temperature differs");
    require(std::abs(got.entropy_residual_J_per_K)<1e-5,"P,S fixed residual differs");
    ps.fixed_species={{"H2",100}};reject([&]{solve_ps(ps,data);});
    ps.fixed_species.clear();ps.pressure_Pa=-1;reject([&]{solve_ps(ps,data);});
    Interval interval{500,3000,{}};interval.coefficients[2]=2.5;
    Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};
    std::vector<Species> ideal{h};PSRequest analytic;analytic.pressure_Pa=200000;analytic.minimum_K=600;analytic.maximum_K=2000;analytic.element_moles[1]=1;analytic.candidates={"H"};
    analytic.entropy_J_per_K=gas_constant*(2.5*std::log(1200.0)-std::log(2.0));
    auto answer=solve_ps(analytic,ideal);require(std::abs(answer.tp_result.temperature_K-1200)<.001,"analytic ideal-gas entropy");
    analytic.maximum_K=1800;
    std::vector<double> probes;
    const auto evaluate=[&](double t){probes.push_back(t);return solve(Request{t,analytic.pressure_Pa,analytic.element_moles,analytic.candidates,false},ideal);};
    const auto intercepted=solve_ps_with_evaluator(analytic,ideal,evaluate,200);
    require(std::abs(intercepted.tp_result.temperature_K-1200)<.001 && probes.size()==5 && probes[0]==600 && probes[1]==1800 && probes[2]==1200 && probes[3]<1200 && probes[4]>1200,"P,S evaluator did not observe all probes");
    struct ProbeLimit{};
    for(size_t stop=1;stop<=5;++stop){size_t n=0;bool caught=false;try{solve_ps_with_evaluator(analytic,ideal,[&](double t)->Result{if(++n==stop)throw ProbeLimit{};return solve(Request{t,analytic.pressure_Pa,analytic.element_moles,analytic.candidates,false},ideal);},200);}catch(const ProbeLimit&){caught=true;}require(caught && n==stop,"P,S probe limit swallowed");}
    bool eval_cancelled=false;try{solve_ps_with_evaluator(analytic,ideal,[](double)->Result{throw CalculationCancelled(CalculationCancelled::Reason::cancelled);},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"P,S evaluator cancellation swallowed");
    CalculationBudget during;analytic.budget=&during;eval_cancelled=false;try{solve_ps_with_evaluator(analytic,ideal,[&](double t){auto v=solve(Request{t,analytic.pressure_Pa,analytic.element_moles,analytic.candidates,false},ideal);during.cancel();return v;},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"P,S post-probe cancellation lost");analytic.budget=nullptr;
    CalculationBudget failed_probe;analytic.budget=&failed_probe;eval_cancelled=false;try{solve_ps_with_evaluator(analytic,ideal,[&](double)->Result{failed_probe.cancel();throw std::runtime_error("probe failure");},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"P,S cancellation masked by probe failure");analytic.budget=nullptr;
    reject_with([&]{solve_ps_with_evaluator(analytic,ideal,[&](double t){auto v=solve(Request{t,analytic.pressure_Pa,analytic.element_moles,analytic.candidates,false},ideal);v.properties.entropy_J_per_K+=1000;return v;},200);},"P,S inner entropy verification failed");
    analytic.maximum_K=2000;
    auto shifted=interval;shifted.minimum_K=1500;shifted.coefficients[8]=10;ideal[0].intervals[0].maximum_K=1500;ideal[0].intervals.push_back(shifted);reject_with([&]{solve_ps(analytic,ideal);},"P,S bracket crosses discontinuous thermodynamic data");
    ideal={h};CalculationBudget budget;budget.cancel();analytic.budget=&budget;bool cancelled=false;try{solve_ps(analytic,ideal);}catch(const CalculationCancelled&){cancelled=true;}require(cancelled,"P,S cancellation lost");analytic.budget=nullptr;
    auto ion=h;ion.name="H+";ion.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};
    ideal={h,ion,electron};Request ion_tp{1200,200000,analytic.element_moles,{"H","H+","e-"},true};
    auto ion_result=solve(ion_tp,ideal);analytic.candidates=ion_tp.candidates;analytic.ionized=true;analytic.entropy_J_per_K=ion_result.properties.entropy_J_per_K;
    answer=solve_ps(analytic,ideal);require(std::abs(answer.tp_result.temperature_K-1200)<.01,"ionized P,S temperature");
    auto solid=h;solid.name="H(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-1000;
    auto inert=h;inert.name="N";inert.atoms={0,0,0,1};ideal={h,solid,inert};
    // At 2 bar, each equimolar gas has partial pressure 1 bar.
    PSRequest full{2*standard_pressure,5*gas_constant*std::log(1200.),600,1800,
                   {0,1,0,1},{},false,{{"H",1},{"N",1}}};
    const auto fixed_gas=solve_ps(full,ideal);
    require(std::abs(fixed_gas.tp_result.temperature_K-1200)<.001 &&
            std::abs(fixed_gas.entropy_residual_J_per_K)<1e-5,"fully fixed P,S gas mixing");
    auto partial=full;partial.fixed_species.pop_back();
    reject_with([&]{solve_ps(partial,ideal);},"requires candidates");
    full.fixed_species.front().first="H(s)";
    full.allow_condensed=true;
    full.entropy_J_per_K-=gas_constant*std::log(2.); // Only N contributes a pressure term.
    const auto fixed_phases=solve_ps(full,ideal).tp_result;
    require(std::abs(fixed_phases.temperature_K-1200)<.001 &&
            std::abs(fixed_phases.properties.ideal_gas_volume_m3-gas_constant*1200/full.pressure_Pa)<1e-9,
            "fully fixed P,S gas and condensed phase");
    analytic.candidates={"H","H(s)","N"};analytic.ionized=false;analytic.element_moles[3]=1;
    Request condensed_tp{analytic.minimum_K,analytic.pressure_Pa,analytic.element_moles,analytic.candidates,false};
    auto condensed=solve(condensed_tp,ideal);bool positive=false;for(const auto& a:condensed.amounts)if(a.condensed&&a.moles>0)positive=true;
    require(positive,"fixture did not produce positive condensed phase");
    analytic.entropy_J_per_K=condensed.properties.entropy_J_per_K;
    reject_with([&]{solve_ps(analytic,ideal);},"P,S does not support positive condensed phases");
    analytic.allow_condensed=true;
    const auto saturated=solve_ps(analytic,ideal);
    require(saturated.tp_result.temperature_K==analytic.minimum_K,"P,S missed condensed endpoint");
    require(!saturated.tp_result.gas_only_condensed_volume_ignored,"P,S volume model");
    // A forged extensive entropy must still fail with a correct composition.
    reject_with([&]{solve_ps_with_evaluator(analytic,ideal,[&](double t){
        auto q=condensed_tp;q.temperature_K=t;
        auto state=solve(q,ideal);
        for(const auto& a:state.amounts)if(a.condensed)
            state.properties.entropy_J_per_K-=a.moles*nasa_properties(solid,t).s_J_mol_K;
        return state;
    },200);},"P,S inner entropy verification failed");
}
}
int main(){try{run();std::cout<<"P,S checks passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
