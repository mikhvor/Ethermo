#include "shock_segment_search.hpp"
#include "command.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
bool contains(const std::vector<std::string>& v,const char* s){return std::find(v.begin(),v.end(),s)!=v.end();}
int main(){try{
 Interval fit{200,2000,{}};fit.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{fit},false,0,"analytic"};
 ElementVector e{};e[1]=1;const double mol=1/(*element_basis_kg(e));e[1]=mol;
 const double p=100000,T=300,v=mol*gas_constant*T/p,I=2.5*mol*gas_constant*T,du=std::sqrt(100000*v/3);
 ShockRequest q{p,I,v,0,300,600,e,{},false};CalculationBudget budget;
 // For prescribed pressure, check the exact fit boundary separately from
 // both open intervals, and keep the original search limits when requested.
 {
  auto pressure=q;
  pressure.final_pressure_Pa=2*p;
  const auto main=search_shock_ps(pressure,false,{}, {h},budget);
  check(!main.segmented && main.roots.size()==1 && !main.roots[0].expansion &&
        std::abs(main.roots[0].tp_result.temperature_K-400)<1e-5,"PS simple compression changed");
  auto divided=h;
  divided.intervals={{200,400,fit.coefficients},{400,2000,fit.coefficients}};
  const auto smooth=search_shock_ps(pressure,false,{}, {divided},budget);
  check(!smooth.segmented && smooth.roots.size()==1,"continuous gas fits split the PS search");
  divided.intervals[1].coefficients[8]=.5; // Entropy jumps but H remains continuous.
  const auto boundary=search_shock_ps(pressure,false,{}, {divided},budget);
  check(boundary.segmented && !boundary.extended && boundary.roots.size()==1 &&
        boundary.roots[0].tp_result.temperature_K==400,"PS lost or duplicated the fit boundary root");
  auto narrow=pressure;
  narrow.minimum_K=std::nextafter(std::nextafter(400.,0.),0.);
  narrow.maximum_K=std::nextafter(400.,500.);
  const auto tiny=search_shock_ps(narrow,false,{}, {divided},budget);
  check(tiny.roots.size()==1 && tiny.roots[0].tp_result.temperature_K==400,"PS narrow range lost its exact boundary");
  pressure.minimum_K=500;
  bool missed=false;
  try{(void)search_shock_ps(pressure,false,{}, {divided},budget);}
  catch(const ShockEnergyUnbracketed&){missed=true;}
  check(missed,"PS widened an explicit interval");
  const auto more=search_shock_ps(pressure,true,{}, {divided},budget);
  check(more.extended && more.roots.size()==1 && more.roots[0].tp_result.temperature_K==400,
        "PS omitted boundary root in an additional interval");
  CalculationBudget stop;
  stop.cancel();
  bool cancelled=false;
  try{(void)search_shock_ps(pressure,true,{}, {divided},stop);}
  catch(const CalculationCancelled&){cancelled=true;}
  check(cancelled,"PS cancellation hidden");
  // A uniform set in the main interval can be missing an ion whose
  // coefficients start only in the extended range. Never solve it as Noion.
  auto plasma_request=q;
  plasma_request.final_pressure_Pa=2*p;
  plasma_request.ionized=true;
  plasma_request.minimum_K=1000;
  plasma_request.maximum_K=4000;
  auto atom=h;
  atom.intervals[0].maximum_K=6000;
  auto cation=atom;
  cation.name="H+";cation.charge=1;cation.intervals[0].minimum_K=4500;
  auto electron=atom;
  electron.name="e-";electron.atoms={};electron.charge=-1;
  const std::vector<Species> plasma{atom,cation,electron};
  const auto reference=solve(Request{5000,2*p,e,{"H","H+","e-"},true},plasma);
  const double volume=reference.properties.ideal_gas_volume_m3;
  plasma_request.initial_volume_m3_kg=1.5*volume;
  plasma_request.initial_enthalpy_J_kg=reference.properties.enthalpy_J-
      .5*p*(plasma_request.initial_volume_m3_kg+volume);
  bool no_ion=false;
  try{(void)search_shock_ps(plasma_request,false,{},plasma,budget);}
  catch(const IonCoverageError&){no_ion=true;}
  check(no_ion,"PS ignored an explicit interval missing H+");
  const auto hot=search_shock_ps(plasma_request,true,{},plasma,budget);
  check(hot.extended && hot.segmented && hot.roots.size()==1 && hot.roots[0].tp_result.ionized &&
        !hot.roots[0].expansion && std::abs(hot.roots[0].tp_result.temperature_K-5000)<1e-4 &&
        std::any_of(hot.warnings.begin(),hot.warnings.end(),[](const auto& w){return w.find("H+")!=std::string::npos;}),
        "PS failed to find a covered ionized solution above the main interval");

  // A NoSol carbon model can limit the extension independently of
  // the gas fits. Its endpoint remains an admissible temperature.
  const auto limited=search_shock_ps(plasma_request,true,{},plasma,budget,std::array<double,2>{200,4900});
  check(limited.roots.empty() && !limited.extended,"PS extended beyond a model limit");
  const auto at_limit=search_shock_ps(plasma_request,true,{},plasma,budget,std::array<double,2>{200,5000});
  check(at_limit.roots.size()==1 && at_limit.roots[0].tp_result.temperature_K==5000,
        "PS lost a solution on the exact upper model limit");

  // A late timeout after a boundary solution has already been found must
  // still invalidate the entire search.
  auto count_checkpoints=[&](size_t stop_at) {
   size_t calls=0;
   using Clock=CalculationBudget::Clock;
   const auto deadline=Clock::time_point{}+std::chrono::seconds(1);
   CalculationBudget timed(deadline,[&] {return ++calls==stop_at?deadline:Clock::time_point{};});
   auto scan=search_shock_ps(pressure,true,{}, {divided},timed);
   check(scan.roots.size()==1,"PS timed fixture did not find the boundary");
   return calls;
  };
  const auto limit=count_checkpoints(0);
  bool expired=false;
  try{(void)count_checkpoints(limit);}
  catch(const CalculationCancelled& ex){expired=ex.reason()==CalculationCancelled::Reason::deadline;}
  check(expired,"PS preserved a completed root after a late timeout");
 }
 // Incomp can add a gas to a base containing phases in disjoint
 // temperature intervals. Only missing gases invalidate this segment.
 {
  auto strict=q;
  strict.require_complete_gases=true;
  strict.allow_condensed=true;
  auto pressure=strict;
  pressure.final_pressure_Pa=2*p;
  auto cold=h;
  cold.name="H(cr)";cold.condensed=true;cold.intervals[0].maximum_K=250;
  const auto ps=search_shock_ps(pressure,false,{}, {h,cold},budget);
  check(!ps.segmented && ps.roots.size()==1 && std::abs(ps.roots[0].tp_result.temperature_K-400)<1e-5,
        "inactive condensate blocked a complete PS gas interval");
  const auto ws=search_shock_segments(strict,du,{}, {h,cold},budget);
  const auto& found=ws.attempts.at(0);
  check(!ws.interrupted && found.status==ShockSegmentStatus::found && found.result &&
        std::abs(found.result->state.tp_result.temperature_K-400)<.001 &&
        contains(found.unavailable,"H(cr)") && contains(found.omitted_condensed,"H(cr)"),
        "inactive condensate blocked WS or disappeared from its diagnostics");
  // The missing gas follows the unavailable condensate in catalog order.
  auto dimer=cold;
  dimer.name="H2";dimer.condensed=false;dimer.atoms[1]=2;
  const auto blocked=search_shock_ps(pressure,false,{}, {h,cold,dimer},budget);
  check(blocked.roots.empty() && !blocked.warnings.empty() &&
        std::all_of(blocked.warnings.begin(),blocked.warnings.end(),[](const auto& w){return w.find("H2")!=std::string::npos;}),
        "PS failed to identify the missing gas");
  const auto skipped=search_shock_segments(strict,du,{}, {h,cold,dimer},budget);
  const auto& gap=skipped.attempts.at(0);
  check(!skipped.interrupted && gap.status==ShockSegmentStatus::failed && !gap.pressure_trace &&
        gap.error.find("H2")!=std::string::npos && contains(gap.omitted_condensed,"H(cr)"),
        "WS failed to identify the missing gas before scanning pressures");
 }
 // A missing fit can be ruled out without dispatching a pressure scan.
 // A DEL which removes the last carrier everywhere is still an error.
 {
  auto limited=h;
  limited.intervals[0].maximum_K=420;
  const auto scan=search_shock_segments(q,du,{}, {limited},budget);
  check(scan.skipped_missing_elements && !scan.interrupted && scan.attempts.size()==2 &&
        scan.attempts[1].status==ShockSegmentStatus::failed && !scan.attempts[1].pressure_trace &&
        scan.attempts[1].error.find(" H")!=std::string::npos,"missing WS carrier sent to solver");
  check(scan.attempts[0].status==ShockSegmentStatus::found &&
        std::abs(scan.attempts[0].result->state.tp_result.temperature_K-400)<.001,
        "missing upper carrier blocked lower WS solution");
  const auto removed=search_shock_segments(q,du,{"H"}, {limited},budget);
  check(removed.interrupted && !removed.skipped_missing_elements && !removed.attempts[0].result,
        "permanently missing carrier treated as a temperature gap");
 }
 auto manual=q;manual.candidates={"H"};bool rejected=false;
 try{(void)search_shock_segments(manual,du,{},std::vector<Species>{h},budget);}catch(const std::runtime_error&){rejected=true;}
 check(rejected,"manual candidates silently replaced");
 CalculationBudget other;auto conflicting=q;conflicting.budget=&other;rejected=false;
 try{(void)search_shock_segments(conflicting,du,{},std::vector<Species>{h},budget);}catch(const std::runtime_error&){rejected=true;}
 check(rejected,"conflicting budget silently replaced");
 auto matching=q;matching.budget=&budget;
 check(search_shock_segments(matching,du,{},std::vector<Species>{h},budget).attempts[0].status==ShockSegmentStatus::found,"matching budget rejected");
 auto one=search_shock_segments(q,du,{},std::vector<Species>{h},budget);
 check(one.plan && one.attempts.size()==1 && one.plan->boundaries.size()==2,"plan");
 check(one.attempts[0].status==ShockSegmentStatus::found,"local root absent");
 check(one.attempts[0].pressure_trace && one.attempts[0].pressure_trace->status==ShockPressureStatus::ok && one.attempts[0].pressure_trace->count>0,"strict pressure trace absent");
 check(std::abs(one.attempts[0].result->state.tp_result.temperature_K-400)<.001,"wrong temperature");
 check(std::abs(one.attempts[0].result->state.hugoniot_residual_J_kg)<1e-8*one.attempts[0].result->state.energy_scale_J_kg,"bad energy");
 const auto instant=CalculationBudget::Clock::now();std::size_t checkpoints=0;
 CalculationBudget observe(instant+std::chrono::hours(1),[&]{++checkpoints;return instant;});
 check(search_shock_segments(q,du,{},std::vector<Species>{h},observe).attempts[0].status==ShockSegmentStatus::found,"counted search failed");
 const auto final_checkpoint=checkpoints;checkpoints=0;
 CalculationBudget at_end(instant+std::chrono::hours(1),[&]{return ++checkpoints>=final_checkpoint ? instant+std::chrono::hours(2) : instant;});
 auto final_stop=search_shock_segments(q,du,{},std::vector<Species>{h},at_end);
 check(final_stop.interrupted && final_stop.attempts[0].status==ShockSegmentStatus::unsearched && !final_stop.attempts[0].result,"cancelled result published");
 q.minimum_K=800;q.maximum_K=900;
 auto missed=search_shock_segments(q,du,{},std::vector<Species>{h},budget);
 check(missed.plan && missed.attempts[0].status==ShockSegmentStatus::sampled_unbracketed,"explicit range was not classified");
 check(!missed.interrupted && missed.attempts[0].pressure_trace && missed.attempts[0].pressure_trace->count==33,"sampled diagnostic missing");
 q.minimum_K=300;q.maximum_K=600;
 // The temperature split comes from a condensed species; H remains the only gas.
 auto marker=h;marker.name="H(marker)";marker.condensed=true;marker.intervals[0].minimum_K=420;
 struct ResetHooks {~ResetHooks(){testing::set_shock_pressure_hook({});testing::set_shock_pressure_request_hook({});}} reset_hooks;
 {
  // The upper segment has energy roots, all above the requested velocity jump.
  const std::vector<Species> split_at_420{h,marker};
  const auto search=search_shock_segments(q,du,{},split_at_420,budget);
  check(!search.interrupted && search.stop_reason.empty() && search.attempts.size()==2 &&
        search.attempted_order==std::vector<std::size_t>({1,0}),"velocity miss stopped the segment search");
  const auto& upper=search.attempts[1];
  const auto& lower=search.attempts[0];
  check(upper.status==ShockSegmentStatus::velocity_unbracketed && !upper.result && !upper.error.empty() &&
        upper.pressure_trace && upper.pressure_trace->status==ShockPressureStatus::velocity_unbracketed &&
        upper.pressure_trace->count==33,"velocity miss lost its distinct segment status or trace");
  check(lower.status==ShockSegmentStatus::found && lower.result &&
        std::abs(lower.result->state.tp_result.temperature_K-400)<.001,"lower segment lost the 400 K solution");

  // An unrelated error on the last probe can have exactly the same message.
  unsigned probes=0;
  testing::set_shock_pressure_hook([&](ShockPressureStage stage,double){
   if(stage==ShockPressureStage::scan && ++probes==33)throw std::runtime_error(upper.error);
  });
  const auto failure=search_shock_segments(q,du,{},split_at_420,budget);
  testing::set_shock_pressure_hook({});
  check(failure.interrupted && failure.attempts.size()==2 && failure.attempted_order==std::vector<std::size_t>{1} &&
        failure.attempts[1].status==ShockSegmentStatus::failed && failure.stop_reason==upper.error &&
        failure.attempts[0].status==ShockSegmentStatus::unsearched,"matched a velocity miss by error text");

  auto upper_only=q;upper_only.minimum_K=420;checkpoints=0;
  const auto measured=search_shock_segments(upper_only,du,{},{h},observe);
  check(measured.attempts.size()==1 && measured.attempts[0].status==ShockSegmentStatus::velocity_unbracketed,
        "single velocity miss not classified");
  const auto publish_tick=checkpoints;checkpoints=0;
  CalculationBudget expire(instant+std::chrono::hours(1),[&]{return ++checkpoints>=publish_tick ? instant+std::chrono::hours(2) : instant;});
  const auto interrupted=search_shock_segments(upper_only,du,{},{h},expire);
  check(interrupted.interrupted && interrupted.stop_reason=="Calculation deadline exceeded" && interrupted.attempts.size()==1 &&
        interrupted.attempts[0].status==ShockSegmentStatus::unsearched && !interrupted.attempts[0].result &&
        interrupted.attempts[0].pressure_trace && interrupted.attempts[0].pressure_trace->status==ShockPressureStatus::velocity_unbracketed,
        "expired budget at segment publication was ignored");
 }
 marker.intervals[0].minimum_K=450;
 std::vector<Species> split{h,marker};
 testing::set_shock_pressure_request_hook([](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan && request.minimum_K>450){request.minimum_K=200;request.maximum_K=201;}});
 auto continuation=search_shock_segments(q,du,{},split,budget);
 check(continuation.attempts.size()==2 && continuation.attempted_order==std::vector<std::size_t>({1,0}) && continuation.attempts[1].status==ShockSegmentStatus::sampled_unbracketed && continuation.attempts[0].status==ShockSegmentStatus::found,"confirmed all-unbracketed did not continue");
 check(continuation.attempts[1].pressure_trace && continuation.attempts[1].pressure_trace->count==33 && continuation.attempts[1].error=="All 33 sampled shock pressures have unbracketed energy roots; between samples is unsearched","sampled trace or warning lost");
 unsigned scans=0;
 testing::set_shock_pressure_hook([&](ShockPressureStage stage,double){if(stage==ShockPressureStage::scan && ++scans==33)throw std::runtime_error("forced 33rd structural error");});
 auto fatal33=search_shock_segments(q,du,{},split,budget);
 check(fatal33.interrupted && fatal33.attempted_order==std::vector<std::size_t>({1}) && fatal33.attempts[1].status==ShockSegmentStatus::failed && fatal33.stop_reason=="forced 33rd structural error","32 unbracketed plus fatal continued");
 testing::set_shock_pressure_hook([](ShockPressureStage stage,double){if(stage==ShockPressureStage::scan)throw 7;});
 auto unknown=search_shock_segments(q,du,{},split,budget);
 check(unknown.interrupted && unknown.attempts[1].status==ShockSegmentStatus::failed && unknown.stop_reason=="Unknown shock search failure" && unknown.attempted_order.size()==1,"unknown error continued");
 testing::set_shock_pressure_hook({});
 std::vector<Species> many{h};
 for(int n=1;n<=9;++n){auto m=marker;m.name="H(marker"+std::to_string(n)+")";m.intervals[0].minimum_K=300+30*n;many.push_back(m);}
 testing::set_shock_pressure_request_hook([](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan){request.minimum_K=200;request.maximum_K=201;}});
 auto bounded=search_shock_segments(q,du,{},many,budget);std::size_t retained=0,omitted=0;
 for(const auto& attempt:bounded.attempts){if(attempt.pressure_trace)++retained;if(attempt.pressure_trace_omitted)++omitted;check(attempt.status==ShockSegmentStatus::sampled_unbracketed,"bounded scan classification");}
 check(!bounded.interrupted && retained==8 && omitted==2,"bounded trace retention");
 marker.intervals[0].minimum_K=350;split={h,marker};
 testing::set_shock_pressure_request_hook([](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan && request.minimum_K<350)throw std::runtime_error("later structural error");});
 auto prior=search_shock_segments(q,du,{},split,budget);
 check(prior.interrupted && prior.attempts[1].status==ShockSegmentStatus::found && prior.attempts[1].result && prior.attempts[0].status==ShockSegmentStatus::failed && prior.stop_reason=="later structural error","earlier result lost after fatal error");
 testing::set_shock_pressure_hook({});testing::set_shock_pressure_request_hook({});
 auto partial=h;partial.name="H2";partial.atoms[1]=2;partial.intervals[0].minimum_K=450;
 auto solid=h;solid.name="H(cr)";solid.condensed=true;
 std::vector<Species> data{h,partial,solid};
 auto s=search_shock_segments(q,du,{},data,budget);
 check(s.plan && s.attempts.size()==2 && !s.attempted_order.empty() && s.attempted_order[0]==1,"segment order");
 if(s.attempts[1].status==ShockSegmentStatus::failed)
     check(s.interrupted && s.attempted_order.size()==1 && s.attempts[0].status==ShockSegmentStatus::unsearched && !s.attempts[1].error.empty() && s.stop_reason==s.attempts[1].error && s.attempts[1].pressure_trace && s.attempts[1].pressure_trace->status==ShockPressureStatus::fatal,"fatal segment error or reason was skipped");
 else check(s.attempted_order==std::vector<std::size_t>({1,0}),"search did not continue after success");
 check(contains(s.attempts[0].unavailable,"H2") && contains(s.attempts[0].omitted_condensed,"H(cr)"),"incomplete coverage hidden");
 check(!contains(s.attempts[0].candidates,"H(cr)") && contains(s.attempts[1].candidates,"H2"),"gas candidate selection");
 CalculationBudget cancelled;cancelled.cancel();auto stopped=search_shock_segments(q,du,{},data,cancelled);
 check(stopped.interrupted && !stopped.plan && !stopped.stop_reason.empty(),"planning cancellation hidden");
 const auto start=CalculationBudget::Clock::now();std::size_t calls=0;
 CalculationBudget count(start+std::chrono::hours(1),[&]{++calls;return start;});
 (void)plan_shock_temperature_segments(e,false,{},300,600,data,{},&count);
 const auto plan_calls=calls;calls=0;
 CalculationBudget interrupt(start+std::chrono::hours(1),[&]{return ++calls>plan_calls ? start+std::chrono::hours(2) : start;});
 stopped=search_shock_segments(q,du,{},data,interrupt);
 check(stopped.interrupted && stopped.plan && stopped.attempts.size()==2 && stopped.attempted_order.empty(),"post-planning cancellation hidden");
 check(stopped.attempts[0].status==ShockSegmentStatus::unsearched && contains(stopped.attempts[0].unavailable,"H2"),"unsearched metadata lost");
 calls=0;
 CalculationBudget during(start+std::chrono::hours(1),[&]{return ++calls>plan_calls+3 ? start+std::chrono::hours(2) : start;});
 stopped=search_shock_segments(q,du,{},data,during);
 check(stopped.interrupted && stopped.attempted_order==std::vector<std::size_t>{1},"in-solver cancellation hidden");
 check(stopped.attempts[1].status==ShockSegmentStatus::unsearched && stopped.attempts[0].status==ShockSegmentStatus::unsearched,"interrupted segment reported failure");
 // Covered ions must not manufacture a fully ionized gas merely because the
 // neutral gas starts later. A condensed carrier cannot replace a gas here.
 ElementVector he_atoms{};he_atoms[*element_index("He")]=1;
 const double he_moles=1/(*element_basis_kg(he_atoms));he_atoms[*element_index("He")]=he_moles;
 Interval neutral_fit{300,301,{}};neutral_fit.coefficients[2]=2.5;
 Interval ion_fit{298.15,301,{}};ion_fit.coefficients[2]=2.5;
 Species he{"He",{},false,{neutral_fit},false,0,"fixture"};he.atoms[*element_index("He")]=1;
 Species hep{"He+",{},false,{ion_fit},false,0,"fixture",1};hep.atoms[*element_index("He")]=1;
 Species el{"e-",{},false,{ion_fit},false,0,"fixture",-1};
 Species solid_he{"He(cr)",{},true,{ion_fit},false,0,"fixture"};solid_he.atoms[*element_index("He")]=1;
 ShockRequest noble{100000,2.5*he_moles*gas_constant*300,he_moles*gas_constant*300/100000,0,298.15,301,he_atoms,{},true};
 auto nob=search_shock_segments(noble,1,{},std::vector<Species>{he,hep,el,solid_he},budget);
 check(nob.attempts.size()==2,"noble segment count");
 auto low=noble;low.maximum_K=300;
 auto low_result=search_shock_segments(low,1,{},std::vector<Species>{he,hep,el,solid_he},budget);
 check(low_result.attempts[0].status==ShockSegmentStatus::failed && low_result.attempts[0].error.find("no covered neutral carrier")!=std::string::npos,"WS accepted ion-only gas segment");
 auto high=noble;high.minimum_K=300;
 auto high_result=search_shock_segments(high,1,{},std::vector<Species>{he,hep,el,solid_he},budget);
 check(high_result.attempts[0].status!=ShockSegmentStatus::unsearched && high_result.attempts[0].error.find("no covered neutral carrier")==std::string::npos,"WS rejected covered neutral gas segment");
 auto deliberately_ionized=search_shock_segments(noble,1,{"He"},std::vector<Species>{he,hep,el,solid_he},budget);
 check(deliberately_ionized.attempts.size()==1 && deliberately_ionized.attempts[0].status!=ShockSegmentStatus::unsearched &&
       deliberately_ionized.attempts[0].error.find("no covered neutral carrier")==std::string::npos,"WS ignored intentional DEL of every gas carrier");
 std::cout<<"shock segment search passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
