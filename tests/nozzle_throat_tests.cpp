#include "nozzle_throat.hpp"
#include "command.hpp"
#include "dos_parser.hpp"
#include <cmath>
#include <chrono>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool x,const char* s){if(!x)throw std::runtime_error(s);}
template<class F> void reject(F f){try{f();}catch(const std::runtime_error&){return;}throw std::runtime_error("invalid throat accepted");}
template<class F> void reject_reason(F f,const char* text){try{f();}catch(const std::runtime_error& e){check(std::string(e.what()).find(text)!=std::string::npos,"unexpected rejection reason");return;}throw std::runtime_error("invalid throat accepted");}
int main(){try{
 Interval interval{500,3000,{}};interval.coefficients[2]=3.5;
 Species gas{"N2",{0,0,0,2},false,{interval},false,0,"analytic"};std::vector<Species> data{gas};
 NozzleRequest request;request.chamber={2000,200000,{}, {"N2"},false};request.chamber.element_moles[3]=2;
 request.minimum_K=1000;request.maximum_K=2200;request.basis_kg=*element_basis_kg(request.chamber.element_moles);
 const auto result=solve_nozzle_throat(request,data);
 for(const auto& w:result.state.warnings)check(w.find("throat, condensed volume")==std::string::npos,"contradictory throat warning");
 const double R=gas_constant/request.basis_kg,expectedP=200000*std::pow(2./2.4,3.5),T=2000*2./2.4,W=std::sqrt(1.4*R*T);
 check(std::abs(result.state.exit.tp_result.pressure_Pa/expectedP-1)<2e-3,"pressure");
 check(std::abs(result.state.exit.tp_result.temperature_K/T-1)<2e-3,"temperature");
 check(std::abs(result.state.velocity_m_s/W-1)<2e-3 && std::abs(result.sound_speed_m_s.value()/W-1)<2e-3,"sonic velocity");
 check(result.state.exit.tp_result.pressure_Pa>result.search_pressure_bracket_Pa[0]&&result.state.exit.tp_result.pressure_Pa<result.search_pressure_bracket_Pa[1],"interior");
 auto bad=request;bad.minimum_K=1900;reject([&]{solve_nozzle_throat(bad,data);});
 bad=request;bad.basis_kg*=2;reject([&]{solve_nozzle_throat(bad,data);});
 CalculationBudget budget;budget.cancel();bad=request;bad.budget=&budget;bool cancelled=false;try{solve_nozzle_throat(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 auto solid=gas;solid.name="N2(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-100000;data.push_back(solid);bad=request;bad.chamber.candidates.push_back("N2(s)");reject([&]{solve_nozzle_throat(bad,data);});
 auto broken=gas;broken.intervals[0].maximum_K=1500;auto upper=interval;upper.minimum_K=1500;upper.coefficients[8]=10;broken.intervals.push_back(upper);reject([&]{solve_nozzle_throat(request,{broken});});
 const auto& nasa=nasa_species();bad=request;bad.chamber.candidates=automatic_candidates(bad.chamber.element_moles,1000,2200,false,nasa);
 const auto real=solve_nozzle_throat(bad,nasa);check(real.sound_speed_m_s>0 && std::abs(real.sound_speed_m_s.value()/real.state.velocity_m_s-1)<.002,"NASA gas throat");
 CalculationBudget ion_budget(CalculationBudget::Clock::now()+std::chrono::seconds(30));bad.budget=&ion_budget;
 bad.chamber.ionized=true;bad.chamber.candidates=automatic_ion_candidates(bad.chamber.element_moles,1000,2200,nasa);
 const auto ion=solve_nozzle_throat(bad,nasa);check(ion.state.exit.tp_result.ionized && ion.sound_speed_m_s>0,"NASA ion throat");
 // Controlled evaluator tests only scan and derivative guards; it cannot
 // certify physical equilibrium and is not used by production.
 auto mock=[&](double p){double x=std::log(p/request.chamber.pressure_Pa);NozzleResult r{};r.exit.tp_result.pressure_Pa=p;r.exit.tp_result.properties.ideal_gas_volume_m3=request.basis_kg/p;r.velocity_m_s=1;r.mass_flux_kg_m2_s=100-(x+.6)*(x+.6);return r;};
 // A missing low-pressure neighbour can hide the throat even when the
 // maximum itself lies above the temperature floor.
 const auto temperature_limited=[&](const auto& evaluator){
  try{solve_nozzle_throat_with_evaluator(request,evaluator);}
  catch(const NozzleThroatTemperatureLimit&){return true;}
  catch(const std::runtime_error&){return false;}
  throw std::runtime_error("unbracketed throat accepted");
 };
 const auto too_cold=[](double)->NozzleResult{throw PSEntropyBelowRange("cold probe");};
 const auto clipped=[&](double p){
  if(p<.5*request.chamber.pressure_Pa)return too_cold(p);
  return mock(p);
 };
 check(temperature_limited(too_cold),"all cold probes lost the temperature limit");
 check(temperature_limited(clipped),"cold prefix followed by decreasing flux did not signal the temperature limit");
 auto edge=request;edge.refine_temperature_edge=true;
 const auto recovered=solve_nozzle_throat_with_evaluator(edge,clipped);
 check(std::abs(std::log(recovered.state.exit.tp_result.pressure_Pa/request.chamber.pressure_Pa)+.6)<1e-4 &&
       recovered.search_pressure_bracket_Pa[0]>=.5*request.chamber.pressure_Pa,"lost throat within warm pressure interval");
 reject([&]{solve_nozzle_throat_with_evaluator(edge,[&](double p){
  if(p<.56*request.chamber.pressure_Pa)return too_cold(p);
  return mock(p);
 });});
 reject_reason([&]{solve_nozzle_throat_with_evaluator(edge,[&](double p){
  if(p>.51*request.chamber.pressure_Pa && p<.53*request.chamber.pressure_Pa)
   throw std::runtime_error("edge solver failure");
  return clipped(p);
 });},"edge solver failure");
 check(!temperature_limited([&](double p){
  if(p<.011*request.chamber.pressure_Pa)throw std::runtime_error("numerical failure");
  return clipped(p);
 }),"numerical failure in cold prefix triggered a temperature retry");
 check(!temperature_limited([&](double p){
  if(p>.65*request.chamber.pressure_Pa && p<.7*request.chamber.pressure_Pa)return too_cold(p);
  return clipped(p);
 }),"internal cold gap triggered a temperature retry");
 check(!temperature_limited([&](double p){
  auto r=clipped(p);r.mass_flux_kg_m2_s=p;return r;
 }),"increasing flux after cold prefix triggered a temperature retry");
 const double gap=std::log(.01)+(std::log(.98)-std::log(.01))*10/24.;
 reject_reason([&]{solve_nozzle_throat_with_evaluator(request,[&](double p){if(std::abs(std::log(p/request.chamber.pressure_Pa)-gap)<.01)throw std::runtime_error("injected gap");return mock(p);});},"internal failed probe");
 reject_reason([&]{solve_nozzle_throat_with_evaluator(request,[&](double p){auto r=mock(p);r.mass_flux_kg_m2_s=100+std::cos(6*std::log(p/request.chamber.pressure_Pa));return r;});},"one interior local maximum");
 reject_reason([&]{solve_nozzle_throat_with_evaluator(request,[&](double p){auto r=mock(p);double x=std::log(p/request.chamber.pressure_Pa);r.exit.tp_result.properties.ideal_gas_volume_m3*=1+.0005*std::sin(300*(x+.6));return r;});},"numerically indeterminate");
 // Strict scan records every call and never hides structural failures.
 ThroatTrace trace;
 auto strict=solve_nozzle_throat_strict(request,mock,trace);
 check(strict.sound_speed_m_s>0 && trace.count==52 && trace.dropped==0,"strict successful trace count");
 check(trace.probes[0].stage==ThroatProbeStage::scan && trace.probes[24].stage==ThroatProbeStage::scan &&
       trace.probes[25].stage==ThroatProbeStage::refine && trace.probes[47].stage==ThroatProbeStage::center &&
       trace.probes[51].stage==ThroatProbeStage::derivative,"strict stage trace");
 for(size_t i=0;i<trace.count;++i)check(trace.probes[i].status==ThroatProbeStatus::ok,"successful probe status");
 bool strict_cold=false;
 try{solve_nozzle_throat_strict(request,clipped,trace);}catch(const PSEntropyBelowRange&){strict_cold=true;}
 check(strict_cold && trace.count==1 && trace.probes[0].status==ThroatProbeStatus::fatal,"strict scan skipped or reclassified cold probe");
 reject_reason([&]{solve_nozzle_throat_strict(request,[&](double){throw std::runtime_error("structural failure");return mock(1);},trace);},"structural failure");
 check(trace.count==1 && trace.probes[0].status==ThroatProbeStatus::fatal && std::string(trace.probes[0].error.data())=="structural failure","fatal propagated and traced");
 reject_reason([&]{solve_nozzle_throat_strict(request,[&](double p){if(std::abs(std::log(p/request.chamber.pressure_Pa)-gap)<.01)throw ThroatRecoverableError("numerical gap");return mock(p);},trace);},"internal failed probe");
 check(trace.count==25 && trace.probes[10].status==ThroatProbeStatus::recoverable,"recoverable gap traced");
 reject_reason([&]{solve_nozzle_throat_strict(request,[&](double){throw std::runtime_error(std::string(400,'x'));return mock(1);},trace);},"xxxx");
 check(trace.probes[0].error_truncated && std::string(trace.probes[0].error.data()).size()==255,"bounded error text");
 CalculationBudget strict_budget;auto strict_request=request;strict_request.budget=&strict_budget;
 cancelled=false;try{solve_nozzle_throat_strict(strict_request,[&](double){strict_budget.cancel();throw std::runtime_error("before cancel");return mock(1);},trace);}catch(const CalculationCancelled&){cancelled=true;}
 check(cancelled && trace.count==1 && trace.probes[0].status==ThroatProbeStatus::cancelled && std::string(trace.probes[0].error.data())=="before cancel","cancellation precedence and cause");
 // Explicit recoverable exceptions only split the initial scan; later stages fail closed.
 for(const auto injected : {std::pair<int,ThroatProbeStage>{25,ThroatProbeStage::refine}, {47,ThroatProbeStage::center}, {48,ThroatProbeStage::derivative}}){
  int calls=0;bool caught=false;
  try{solve_nozzle_throat_strict(request,[&](double p){if(calls++==injected.first)throw ThroatRecoverableError("later numerical error");return mock(p);},trace);}catch(const ThroatRecoverableError&){caught=true;}
  check(caught && trace.count==static_cast<size_t>(injected.first+1) && trace.probes[injected.first].stage==injected.second && trace.probes[injected.first].status==ThroatProbeStatus::recoverable,"recoverable later stage propagates");
 }
 bool nonstandard=false;try{solve_nozzle_throat_strict(request,[&](double)->NozzleResult{throw 7;},trace);}catch(int v){nonstandard=v==7;}
 check(nonstandard && trace.count==1 && trace.probes[0].status==ThroatProbeStatus::fatal,"nonstandard exception propagates");
 CalculationBudget pre_cancel;pre_cancel.cancel();strict_request=request;strict_request.budget=&pre_cancel;
 cancelled=false;try{solve_nozzle_throat_strict(strict_request,mock,trace);}catch(const CalculationCancelled&){cancelled=true;}
 check(cancelled && trace.interrupted && trace.interruption_reason==CalculationCancelled::Reason::cancelled && trace.count==0,"pre-cancellation reported");
 auto clock_now=CalculationBudget::Clock::now();CalculationBudget deadline_budget(clock_now+std::chrono::seconds(1),[&]{return clock_now;});strict_request.budget=&deadline_budget;
 cancelled=false;try{solve_nozzle_throat_strict(strict_request,[&](double p){clock_now+=std::chrono::seconds(2);return mock(p);},trace);}catch(const CalculationCancelled& e){cancelled=e.reason()==CalculationCancelled::Reason::deadline;}
 check(cancelled && trace.interrupted && trace.interruption_reason==CalculationCancelled::Reason::deadline && trace.count==1 && trace.probes[0].status==ThroatProbeStatus::deadline,"deadline reported");
 std::cout<<"Nozzle throat tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
