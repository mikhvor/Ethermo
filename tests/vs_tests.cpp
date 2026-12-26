#include "vs.hpp"
#include "json_test.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace ethermo;
namespace {
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
template<class F> void reject(F f){bool caught=false;try{f();}catch(const std::runtime_error&){caught=true;}require(caught,"invalid V,S accepted");}
template<class F> void reject_with(F f,const char* expected){try{f();}catch(const std::runtime_error& e){if(std::string(e.what()).find(expected)!=std::string::npos)return;throw std::runtime_error(std::string("unexpected rejection: ")+e.what());}throw std::runtime_error(std::string("expected rejection: ")+expected);}
void run() {
    const auto& data=nasa_species();
    Request tp{2000,0,{}, {"H2","O2","H2O","H","O","OH"},false,0.2};tp.element_moles[1]=4;tp.element_moles[2]=2;
    auto expected=solve(tp,data);
    VSRequest ps;ps.volume_m3=tp.volume_m3.value();ps.entropy_J_per_K=expected.properties.entropy_J_per_K;ps.minimum_K=1500;ps.maximum_K=2500;ps.element_moles=tp.element_moles;ps.candidates=tp.candidates;
    auto got=solve_vs(ps,data);require(std::abs(got.tv_result.temperature_K-2000)<.01,"V,S temperature differs");
    require(std::abs(got.entropy_residual_J_per_K)<1e-5,"V,S residual differs");
    ps.entropy_J_per_K=solve(Request{1500,0,tp.element_moles,tp.candidates,false,tp.volume_m3},data).properties.entropy_J_per_K;
    got=solve_vs(ps,data);require(got.tv_result.temperature_K==1500,"V,S lower endpoint");
    ps.entropy_J_per_K=-1e9;
    bool interval_miss=false;
    try {solve_vs(ps,data);}
    catch(const InverseRootNotBracketed& e) {interval_miss=e.endpoints && e.endpoints->lower_SI>ps.entropy_J_per_K;}
    require(interval_miss,"V,S did not report a verified interval miss");
    ps.entropy_J_per_K=expected.properties.entropy_J_per_K;ps.candidates.push_back("H2");reject([&]{solve_vs(ps,data);});ps.candidates.pop_back();
    ps.minimum_K=500;ps.maximum_K=7000;reject([&]{solve_vs(ps,data);});
    ps.minimum_K=1500;ps.maximum_K=2500;
    Request fixed=tp;fixed.fixed_species={{"H2",.1}};expected=solve(fixed,data);
    ps.fixed_species=fixed.fixed_species;ps.entropy_J_per_K=expected.properties.entropy_J_per_K;got=solve_vs(ps,data);
    require(std::abs(got.tv_result.temperature_K-2000)<.01,"V,S fixed temperature differs");
    require(std::abs(got.entropy_residual_J_per_K)<1e-5,"V,S fixed residual differs");
    ps.fixed_species={{"H2",100}};reject([&]{solve_vs(ps,data);});
    ps.fixed_species.clear();ps.volume_m3=-1;reject([&]{solve_vs(ps,data);});
    Interval interval{500,3000,{}};interval.coefficients[2]=2.5;
    Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};
    std::vector<Species> ideal{h};VSRequest analytic;analytic.volume_m3=gas_constant*1200/200000;analytic.minimum_K=600;analytic.maximum_K=2000;analytic.element_moles[1]=1;analytic.candidates={"H"};
    analytic.entropy_J_per_K=gas_constant*(2.5*std::log(1200.0)-std::log(2.0));
    auto answer=solve_vs(analytic,ideal);require(std::abs(answer.tv_result.temperature_K-1200)<.001,"analytic ideal-gas entropy");
    analytic.maximum_K=1800;
    auto full=analytic;full.candidates.clear();full.fixed_species={{"H",1}};
    const auto fixed_gas=solve_vs(full,ideal);
    require(std::abs(fixed_gas.tv_result.temperature_K-1200)<.001 &&
            std::abs(fixed_gas.tv_result.pressure_Pa-200000)<.001,"fully fixed V,S gas state");
    auto partial=full;partial.fixed_species.front().second=std::nextafter(1.,0.);
    reject_with([&]{solve_vs(partial,ideal);},"requires candidates");
    auto short_data=ideal;short_data.front().intervals.front().minimum_K=700;
    reject_with([&]{solve_vs(full,short_data);},"bracket crosses missing data");
    std::vector<double> probes;
    const auto evaluate=[&](double t){probes.push_back(t);return solve(Request{t,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3},ideal);};
    const auto intercepted=solve_vs_with_evaluator(analytic,ideal,evaluate,200);
    require(std::abs(intercepted.tv_result.temperature_K-1200)<.001 && probes.size()==5 && probes[0]==600 && probes[1]==1800 && probes[2]==1200 && probes[3]<1200 && probes[4]>1200,"V,S evaluator did not observe all probes");
    struct ProbeLimit{};
    for(size_t stop=1;stop<=5;++stop){size_t n=0;bool caught=false;try{solve_vs_with_evaluator(analytic,ideal,[&](double t)->Result{if(++n==stop)throw ProbeLimit{};return solve(Request{t,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3},ideal);},200);}catch(const ProbeLimit&){caught=true;}require(caught && n==stop,"V,S probe limit swallowed");}
    bool eval_cancelled=false;try{solve_vs_with_evaluator(analytic,ideal,[](double)->Result{throw CalculationCancelled(CalculationCancelled::Reason::cancelled);},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"V,S evaluator cancellation swallowed");
    CalculationBudget during;analytic.budget=&during;eval_cancelled=false;try{solve_vs_with_evaluator(analytic,ideal,[&](double t){auto v=solve(Request{t,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3},ideal);during.cancel();return v;},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"V,S post-probe cancellation lost");analytic.budget=nullptr;
    CalculationBudget failed_probe;analytic.budget=&failed_probe;eval_cancelled=false;try{solve_vs_with_evaluator(analytic,ideal,[&](double)->Result{failed_probe.cancel();throw std::runtime_error("probe failure");},200);}catch(const CalculationCancelled& e){eval_cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(eval_cancelled,"V,S cancellation masked by probe failure");analytic.budget=nullptr;
    reject_with([&]{solve_vs_with_evaluator(analytic,ideal,[&](double t){auto v=solve(Request{t,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3},ideal);v.properties.ideal_gas_volume_m3*=2;return v;},200);},"V,S ideal gas volume verification failed");
    analytic.maximum_K=2000;
    answer.warnings.push_back("escaped \"value\"\n");
    auto encoded=parse(json(answer));
    require(encoded.object.at("tv_result").object.at("temperature_K").number==answer.tv_result.temperature_K,"V,S JSON temperature");
    require(encoded.object.at("warnings").array.back().text==answer.warnings.back(),"V,S JSON escaping");
    analytic.volume_m3*=2;
    answer=solve_vs(analytic,ideal);
    require(std::abs(answer.tv_result.temperature_K-1200*std::pow(.5,2.0/3.0))<.001,"analytic V,S volume dependence");
    analytic.volume_m3/=2;
    auto shifted=interval;shifted.minimum_K=1500;shifted.coefficients[8]=10;ideal[0].intervals[0].maximum_K=1500;ideal[0].intervals.push_back(shifted);reject_with([&]{solve_vs(analytic,ideal);},"V,S bracket crosses discontinuous thermodynamic data");
    analytic.maximum_K=1500;
    reject_with([&]{solve_vs(analytic,ideal);},"V,S bracket crosses discontinuous thermodynamic data");
    analytic.maximum_K=2000;
    analytic.minimum_K=1500;
    analytic.entropy_J_per_K=solve(Request{1750,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3},ideal).properties.entropy_J_per_K;
    require(std::abs(solve_vs(analytic,ideal).tv_result.temperature_K-1750)<.01,"V,S lower endpoint must use upper NASA interval");
    analytic.minimum_K=600;
    ideal={h};CalculationBudget budget;budget.cancel();analytic.budget=&budget;bool cancelled=false;try{solve_vs(analytic,ideal);}catch(const CalculationCancelled&){cancelled=true;}require(cancelled,"V,S cancellation lost");analytic.budget=nullptr;
    auto ion=h;ion.name="H+";ion.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};
    ideal={h,ion,electron};Request ion_tp{1200,0,analytic.element_moles,{"H","H+","e-"},true,analytic.volume_m3};
    auto ion_result=solve(ion_tp,ideal);analytic.candidates=ion_tp.candidates;analytic.ionized=true;analytic.entropy_J_per_K=ion_result.properties.entropy_J_per_K;
    answer=solve_vs(analytic,ideal);require(std::abs(answer.tv_result.temperature_K-1200)<.01,"ionized V,S temperature");
    auto solid=h;solid.name="H(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-1000;
    full.fixed_species.front().first=solid.name;
    reject_with([&]{solve_vs(full,{solid});},"Volume FIX requires gas species");
    full.allow_condensed=true;
    reject_with([&]{solve_vs(full,{solid});},"Volume FIX requires gas species");
    full.allow_fixed_condensate_volume=true;
    reject_with([&]{solve_vs(full,{solid});},"positive gas amount");
    full.element_moles[1]=2;
    full.fixed_species.push_back({"H",1});
    // At 1200 K each mole has S0/R=2.5 ln(T). Only H(g) has a pressure term.
    full.entropy_J_per_K=gas_constant*(5*std::log(1200.)-std::log(2.));
    const auto fixed_mixed=solve_vs(full,{h,solid});
    require(std::abs(fixed_mixed.tv_result.temperature_K-1200)<.001 &&
            std::abs(fixed_mixed.tv_result.pressure_Pa-200000)<.001 &&
            std::abs(fixed_mixed.entropy_residual_J_per_K)<1e-5 &&
            fixed_mixed.tv_result.gas_only_condensed_volume_ignored,"fully fixed V,S gas and condensate");
    require(std::any_of(fixed_mixed.warnings.begin(),fixed_mixed.warnings.end(),
            [](const auto& w){return w.find("Volume includes only ideal gas")!=std::string::npos;}),
            "V,S fixed condensate volume warning missing");
    {
        reject_with([&]{solve_vs_segment(full,{h,solid},InverseDomain::table_node);},"Invalid V,S input");
        auto node=full;node.minimum_K=node.maximum_K=1200;
        auto tabulated=solid;tabulated.intervals.front().minimum_K=1200;
        auto point=tabulated.intervals.front();point.maximum_K=1200;point.coefficients[8]=10;
        tabulated.astra_point_fits={point};
        const std::vector<Species> table{h,tabulated};
        // Only the tabulated point adds 10 R to the entropy of the fixed solid.
        node.entropy_J_per_K+=10*gas_constant;
        const auto result=solve_vs_segment(node,table,InverseDomain::table_node);
        require(result.tv_result.temperature_K==1200 && result.temperature_bracket_K==std::array<double,2>{1200,1200} &&
                result.iterations==0 && std::abs(result.entropy_residual_J_per_K)<1e-5 &&
                result.tv_result.gas_only_condensed_volume_ignored,"V,S fixed condensate table node");
        reject_with([&]{solve_vs(node,table);},"Invalid V,S input");
        reject_with([&]{solve_vs_segment(node,table,InverseDomain::interval);},"Invalid V,S input");
        reject_with([&]{solve_vs_with_evaluator(node,table,evaluate,200);},"Invalid V,S input");
        node.entropy_J_per_K=full.entropy_J_per_K;
        bool missed=false;
        try {solve_vs_segment(node,table,InverseDomain::table_node);}
        catch(const InverseRootNotBracketed& e) {
            missed=e.endpoints && e.endpoints->lower_K==1200 && e.endpoints->upper_K==1200 &&
                   e.endpoints->lower_SI==e.endpoints->upper_SI && e.endpoints->lower_SI>node.entropy_J_per_K;
        }
        require(missed,"V,S did not report a verified table node miss");
    }
    auto inert=h;inert.name="N";inert.atoms={0,0,0,1};ideal={h,solid,inert};
    analytic.candidates={"H","H(s)","N"};analytic.ionized=false;analytic.element_moles[3]=1;
    Request condensed_tp{analytic.minimum_K,0,analytic.element_moles,analytic.candidates,false,analytic.volume_m3};
    auto condensed=solve(condensed_tp,ideal);bool positive=false;for(const auto& a:condensed.amounts)if(a.condensed&&a.moles>0)positive=true;
    require(positive,"fixture did not produce positive condensed phase");
    analytic.entropy_J_per_K=condensed.properties.entropy_J_per_K;
    reject_with([&]{solve_vs(analytic,ideal);},"V,S does not support positive condensed phases");
    analytic.allow_condensed=true;
    const auto saturated=solve_vs(analytic,ideal);
    require(saturated.tv_result.temperature_K==analytic.minimum_K,"V,S missed condensed endpoint");
    require(saturated.tv_result.gas_only_condensed_volume_ignored,"V,S volume model");
    // A forged extensive entropy must still fail with a correct composition.
    reject_with([&]{solve_vs_with_evaluator(analytic,ideal,[&](double t){
        auto q=condensed_tp;q.temperature_K=t;
        auto state=solve(q,ideal);
        for(const auto& a:state.amounts)if(a.condensed)
            state.properties.entropy_J_per_K-=a.moles*nasa_properties(solid,t).s_J_mol_K;
        return state;
    },200);},"V,S inner entropy verification failed");
}
}
int main(){try{run();std::cout<<"V,S checks passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
