#include "segment_execute.hpp"
#include "segment_report.hpp"
#include "calculation_budget.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
using namespace ethermo;
static_assert(!std::is_invocable_v<decltype(&execute_segment_search),const SegmentPlan&,double,double,const std::vector<Species>&,const SegmentExecutionLimits&,const CalculationBudget*>,
              "executor must not accept a mutable prebuilt plan");
namespace {
void require(bool v,const char* message){if(!v)throw std::runtime_error(message);}
Interval interval(double lo,double hi,double shift=0){Interval r{lo,hi,{}};r.coefficients[2]=2.5;r.coefficients[7]=shift;return r;}
std::vector<Species> data(){return {{"H",{0,1,0,0},false,{interval(500,1000),interval(1000,1500,-1250)},false,0,"fixture"}};}
SegmentPointInput hp(){SegmentPointInput p;p.pressure_Pa=standard_pressure;p.element_moles[1]=1;p.target_energy_J=2.5*gas_constant*800;return p;}
std::vector<Species> pure_phase_catalog(){
 // Equal heat capacities, with the condensed phase lower by 1200 R in
 // enthalpy and R in entropy. At standard pressure the switch is at 1200 K.
 auto solid=interval(500,1500,-1200);
 solid.coefficients[8]=-1;
 return {
     {"Ar",formula_atoms("Ar"),false,{interval(500,1500)},false,0,"fixture"},
     {"Ar(c)",formula_atoms("Ar"),true,{solid},false,0,"fixture"}};
}
void fixed_volume_phases(){
 auto catalog=pure_phase_catalog();
 auto& solid=catalog.back();
 solid.intervals.front().maximum_K=1000;
 auto liquid=solid;
 liquid.name="Ar(L)";
 liquid.intervals.front().minimum_K=1000;
 liquid.intervals.front().maximum_K=1500;
 catalog.push_back(liquid);
 for(auto mode:{SegmentMode::uv,SegmentMode::vs})for(bool fully_fixed:{false,true}) {
  SegmentPointInput p;
  p.mode=mode;p.volume_m3=gas_constant*1000/standard_pressure;
  p.element_moles=formula_atoms("Ar");
  p.allow_fixed_condensate_volume=true;
  p.allow_condensed_entropy=true;
  p.fixed_species={{"Ar(c)",.25}};
  p.fixed_condensates={{"Ar(c)",{"Ar(c)","Ar(L)"}}};
  if(fully_fixed)p.fixed_species.emplace_back("Ar",.75);
  for(double t:{500.,750.,1250.,1500.}) {
   const double ratio=.75*t/1000;
   p.target_energy_J=gas_constant*(1.75*t-300);
   p.target_entropy_J_per_K=gas_constant*(2.5*std::log(t)-.25-.75*std::log(ratio));
   const auto result=execute_segment_search({p},500,1500,catalog);
   const auto& point=result.points.at(0);
   const auto& interior=point.segments.at(t<1000?0:1);
   const auto& boundary=point.boundaries.at(t<1000?0:2);
   const bool edge=t==500 || t==1500;
   require((edge?boundary.status:interior.status)==SegmentAttemptStatus::root,"missing volume FIX root");
   require(!point.boundaries.at(1).state,"ambiguous volume FIX phase accepted");
   const auto& state=edge ? boundary.state.value() :
       mode==SegmentMode::vs ? interior.vs.value().tv_result : interior.uv.value().tv_result;
   require(state.gas_only_condensed_volume_ignored && std::abs(state.temperature_K-t)<.001 &&
           std::abs(state.pressure_Pa/standard_pressure-ratio)<1e-6,
           "wrong volume FIX temperature, pressure or model");
   const std::string expected=t<1000?"Ar(c)":"Ar(L)";
   require(state.amounts.size()==2 && std::any_of(state.amounts.begin(),state.amounts.end(),
       [&](const auto& a){return a.name==expected && a.condensed && a.moles==.25;}),
       "wrong volume FIX phase assignment");
  }
  p.fixed_species={{"Ar(c)",1}};
  const auto invalid=execute_segment_search({p},500,1500,catalog);
  require(!invalid.roots && !invalid.plan.points.at(0).error.empty(),"segment accepted a fully condensed FIX without gas");
 }
}
void pure_phase_hp(){
 const auto catalog=pure_phase_catalog();
 auto p=hp();p.element_moles=formula_atoms("Ar");
 for(double t:{800.,1300.}){
  p.target_energy_J=gas_constant*(2.5*t-(t<1200?1200.:0.));
  const auto result=execute_segment_search({p},500,1500,catalog);
  const auto& attempt=result.points.at(0).segments.at(0);
  require(result.roots==1 && attempt.hp.has_value(),"HP lost root after a pure condensed probe");
  const auto& state=attempt.hp->tp_result;
  require(std::abs(state.temperature_K-t)<.001,"incorrect temperature across phase change");
  require((state.properties.ideal_gas_volume_m3==0)==(t<1200),"wrong volume for pure phase");
 }
 p.target_energy_J=gas_constant*(2.5*1200-600);
 require(!execute_segment_search({p},500,1500,catalog).roots,"HP accepted a jump as a single-phase root");
}
void pure_phase_ps(){
 const auto catalog=pure_phase_catalog();
 SegmentPointInput p;p.mode=SegmentMode::ps;p.pressure_Pa=standard_pressure;p.element_moles=formula_atoms("Ar");
 // At standard pressure S/R is 2.5 ln(T) for the gas and one less for the solid.
 p.target_entropy_J_per_K=gas_constant*(2.5*std::log(500.)-1);
 const auto denied=execute_segment_search({p},500,1500,catalog);
 const auto& edge=denied.points.at(0).boundaries.at(0);
 require(!denied.roots && edge.status==SegmentAttemptStatus::failed && edge.reason.find("gas-only")!=std::string::npos,
         "PS accepted a pure solid without permission");
 p.allow_condensed_entropy=true;
 for(double t:{500.,800.,1300.}){
  const bool solid=t<1200;
  p.target_entropy_J_per_K=gas_constant*(2.5*std::log(t)-(solid?1.:0.));
  const auto result=execute_segment_search({p},500,1500,catalog);
  const auto& point=result.points.at(0);
  const auto& boundary=point.boundaries.at(0);
  const auto& interior=point.segments.at(0);
  if(t==500)
   require(boundary.status==SegmentAttemptStatus::root && boundary.state && boundary.state->temperature_K==t,
           "PS missed the exact pure solid boundary");
  else
   require(result.roots==1 && interior.status==SegmentAttemptStatus::root && interior.ps,
           "PS missed a root across a pure phase transition");
  const auto& state=t==500 ? *boundary.state : interior.ps->tp_result;
  require(std::abs(state.temperature_K-t)<.001,"incorrect pure phase PS temperature");
  require(std::abs(state.properties.entropy_J_per_K-p.target_entropy_J_per_K)<=1.0001e-8*p.target_entropy_J_per_K,
          "pure phase PS entropy mismatch");
  double gas=0,condensed=0;
  for(const auto& a:state.amounts)(a.condensed?condensed:gas)+=a.moles;
  require(std::abs(gas-(solid?0.:1.))<1e-9 && std::abs(condensed-(solid?1.:0.))<1e-9,
          "incorrect pure phase PS amounts");
  require(solid ? state.properties.ideal_gas_volume_m3==0 : state.properties.ideal_gas_volume_m3>0,
          "incorrect pure phase PS volume");
 }
 p.target_entropy_J_per_K=gas_constant*(2.5*std::log(1200.)-.5);
 require(!execute_segment_search({p},500,1500,catalog).roots,"PS accepted the entropy jump as a single-phase root");
}
void ionized_pure_phase(){
 auto catalog=pure_phase_catalog();
 // The ionization energy keeps the plasma dilute near the phase change.
 catalog.push_back({"Ar+",formula_atoms("Ar"),false,{interval(500,1500,50000)},false,0,"fixture",1});
 catalog.push_back({"e-",{},false,{interval(500,1500)},false,0,"fixture",-1});
 SegmentPointInput p;p.element_moles=formula_atoms("Ar");p.pressure_Pa=standard_pressure;p.ionized=true;
 const auto gas=solve(Request{1300,p.pressure_Pa,p.element_moles,{"Ar","Ar(c)","Ar+","e-"},true},catalog);
 for(const auto mode:{SegmentMode::hp,SegmentMode::ps}){
  p.mode=mode;p.allow_condensed_entropy=mode==SegmentMode::ps;
  for(double t:{500.,800.,1300.}){
   const bool solid=t<1200;
   p.target_energy_J=solid?gas_constant*(2.5*t-1200):gas.properties.enthalpy_J;
   p.target_entropy_J_per_K=solid?gas_constant*(2.5*std::log(t)-1):gas.properties.entropy_J_per_K;
   const auto result=execute_segment_search({p},500,1500,catalog);
   const auto& point=result.points.at(0);
   const auto& edge=point.boundaries.at(0);
   const auto& interior=point.segments.at(0);
   require(t==500 ? edge.status==SegmentAttemptStatus::root && edge.state && edge.state->temperature_K==t :
           result.roots==1 && interior.status==SegmentAttemptStatus::root,
           "missing ionized pressure root across pure phase transition");
   const auto& state=t==500 ? edge.state.value() :
       mode==SegmentMode::hp ? interior.hp.value().tp_result : interior.ps.value().tp_result;
   require(state.ionized && std::abs(state.temperature_K-t)<.001,"ionized pure phase mode or temperature");
   double ar=-1,condensed=-1,ion=-1,electron=-1;
   for(const auto& a:state.amounts){
    if(a.name=="Ar")ar=a.moles;
    if(a.name=="Ar(c)" && a.condensed)condensed=a.moles;
    if(a.name=="Ar+" && a.charge==1)ion=a.moles;
    if(a.name=="e-" && a.charge==-1)electron=a.moles;
   }
   require(std::abs(ar+ion+condensed-1)<1e-9 && std::abs(ion-electron)<=1e-9*ion &&
           std::abs(state.charge_residual_mol)<=1e-9*ion,"ionized pure phase balance");
   require(solid ? ar==0 && ion==0 && condensed>0 && state.properties.ideal_gas_volume_m3==0 :
           ar>0 && ion>0 && condensed==0 && state.properties.ideal_gas_volume_m3>0,"incorrect ionized pure phase");
  }
  p.target_energy_J=gas_constant*(2.5*1200-600);
  p.target_entropy_J_per_K=gas_constant*(2.5*std::log(1200.)-.5);
  require(!execute_segment_search({p},500,1500,catalog).roots,"ionized pressure search accepted a phase jump");
 }
}
void two_pure_condensates(){
 const auto ar=formula_atoms("Ar"),ne=formula_atoms("Ne");
 const auto gas=interval(500,1500),ion=interval(500,1500,50000);
 auto solid_ne=interval(500,1500,-21000);solid_ne.coefficients[8]=1;
 const std::vector<Species> catalog{
     {"Ar",ar,false,{gas},false,0,"fixture"},{"Ne",ne,false,{gas},false,0,"fixture"},
     {"Ar(c)",ar,true,{interval(500,1500,-20000)},false,0,"fixture"},
     {"Ne(c)",ne,true,{solid_ne},false,0,"fixture"},
     {"Ar+",ar,false,{ion},false,0,"fixture",1},{"Ne+",ne,false,{ion},false,0,"fixture",1},
     {"e-",{},false,{gas},false,0,"fixture",-1}};
 SegmentPointInput p;p.pressure_Pa=standard_pressure;p.element_moles=ar;p.element_moles[*element_index("Ne")]=2;
 for(bool ionized:{false,true})for(auto mode:{SegmentMode::hp,SegmentMode::ps})for(double t:{500.,800.}){
  p.mode=mode;p.ionized=ionized;p.allow_condensed_entropy=mode==SegmentMode::ps;
  // One mole of Ar(c) and two moles of Ne(c), without a mixing term.
  p.target_energy_J=gas_constant*(7.5*t-62000);
  p.target_entropy_J_per_K=gas_constant*(7.5*std::log(t)+2);
  const auto result=execute_segment_search({p},500,1500,catalog);
  const auto& point=result.points.at(0);
  const auto& edge=point.boundaries.at(0);
  const auto& interior=point.segments.at(0);
  require(t==500 ? edge.status==SegmentAttemptStatus::root && edge.state && edge.state->temperature_K==t :
          result.roots==1 && interior.status==SegmentAttemptStatus::root,"missing two-condensate pressure root");
  const auto& state=t==500 ? edge.state.value() :
      mode==SegmentMode::hp ? interior.hp.value().tp_result : interior.ps.value().tp_result;
  require(std::abs(state.temperature_K-t)<.001 && state.ionized==ionized && state.charge_residual_mol==0 &&
          state.properties.ideal_gas_volume_m3==0,"incorrect two-condensate state");
  require(state.amounts.size()==(ionized?7u:4u),"missing two-condensate candidates");
  double ar_solid=0,ne_solid=0;
  for(const auto& a:state.amounts){
   if(a.name=="Ar(c)" && a.condensed)ar_solid=a.moles;
   else if(a.name=="Ne(c)" && a.condensed)ne_solid=a.moles;
   else require(a.moles==0,"nonzero vapor over two pure condensates");
  }
  require(std::abs(ar_solid-1)<1e-9 && std::abs(ne_solid-2)<1e-9,"incorrect independent condensed amounts");
 }
}
void two_roots_and_limits(){
 auto p=hp();const auto cat=data();
 const auto result=execute_segment_search({p},500,1500,cat);
 require(result.unverified && result.plan.unverified && result.roots==2,"two local roots or unverified status lost");
 require(result.plan.points[0].boundaries.size()==3 && result.points[0].segments.size()==2,"discontinuity not kept separate");
 for(const auto& boundary:result.plan.points[0].boundaries)require(boundary.coverage.unverified,"boundary claimed verified");
 for(std::size_t i=0;i<2;++i){const auto& a=result.points[0].segments[i];
  require(a.status==SegmentAttemptStatus::root && a.hp.has_value(),"local HP root missing");
  require(std::abs(a.hp->tp_result.temperature_K-(i?1300:800))<.001,"wrong analytical HP root");
  require(std::abs(a.hp->enthalpy_residual_J)<=1.0001e-8*a.hp->energy_scale_J,"HP energy residual");
  require(a.reason.find("unverified")!=std::string::npos,"local root claimed completeness");
 }
 SegmentExecutionLimits limits;limits.max_results=1;
 const auto capped=execute_segment_search({p},500,1500,cat,limits);
 require(capped.roots==1 && capped.stop_reason.find("result limit")!=std::string::npos,"result cap lost prior root");
 require(capped.points[0].segments[1].status==SegmentAttemptStatus::unverified,"unsearched segment marked verified");
 const auto epoch=CalculationBudget::Clock::now();std::size_t checkpoints=0;
 CalculationBudget count(epoch+std::chrono::seconds(1),[&]{++checkpoints;return epoch;});
 const auto counted=execute_segment_search({p},500,1500,cat,limits,&count);
 require(counted.roots==1 && checkpoints>2,"cannot establish cancellation position");
 std::size_t seen=0;const auto threshold=checkpoints;
 CalculationBudget deadline(epoch+std::chrono::seconds(1),[&]{return ++seen>=threshold?epoch+std::chrono::seconds(2):epoch;});
 const auto interrupted=execute_segment_search({p},500,1500,cat,{},&deadline);
 require(interrupted.roots==1 && interrupted.points[0].segments[0].hp && interrupted.stop_reason.find("deadline")!=std::string::npos,"deadline lost completed root or reason");
 require(interrupted.points[0].segments[1].status==SegmentAttemptStatus::unverified,"deadline claimed unexamined segment");
 for(bool allocation:{false,true}) {
  std::size_t visits=0;
  CalculationBudget fail(epoch+std::chrono::seconds(1),[&]() -> CalculationBudget::TimePoint {
   if(++visits>=checkpoints) {if(allocation)throw std::bad_alloc();throw std::length_error("fixture length");}
   return epoch;
  });
  const auto stopped=execute_segment_search({p},500,1500,cat,{},&fail);
  require(stopped.roots==1 && stopped.points[0].segments[0].hp,"resource failure lost completed root");
  require(stopped.stop_reason==(allocation?"out of memory":"size limit"),"resource failure became ordinary segment failure");
  require(stopped.points[0].segments[1].status==SegmentAttemptStatus::unverified,"resource failure continued execution");
 }
 std::size_t all_checks=0;
 CalculationBudget count_all(epoch+std::chrono::seconds(1),[&]{++all_checks;return epoch;});
 const auto all=execute_segment_search({p},500,1500,cat,{},&count_all);
 require(all.roots==2 && all_checks>2,"cannot establish final checkpoint");
 std::size_t final_count=0;
 CalculationBudget final_stop(epoch+std::chrono::seconds(1),[&]{return ++final_count>=all_checks?epoch+std::chrono::seconds(2):epoch;});
 const auto final=execute_segment_search({p},500,1500,cat,{},&final_stop);
 require(final.roots==2 && final.stop_reason.find("deadline")!=std::string::npos,"final cancellation lost completed roots or stop reason");
 limits={};limits.max_probes=1;const auto probes=execute_segment_search({p},500,1500,cat,limits);
 require(probes.probes==1 && probes.roots==0 && probes.stop_reason.find("Probe limit")!=std::string::npos,"probe cap lost");
 require(probes.points[0].segments[0].status==SegmentAttemptStatus::unverified &&
         !probes.points[0].segments[0].unmatched_endpoints,"unfinished probe used as bracket evidence");
 limits={};limits.max_estimated_output_bytes=1;bool rejected=false;
 try{(void)execute_segment_search({p},500,1500,cat,limits);}catch(const std::exception&){rejected=true;}
 require(rejected,"output limit ignored");
 CalculationBudget stop;stop.cancel();bool cancelled=false;
 try{(void)execute_segment_search({p},500,1500,cat,{},&stop);}catch(const CalculationCancelled& e){cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}
 require(cancelled,"planning cancellation swallowed");
}
void unmatched_joins(){
 auto cat=data();
 auto& hot=cat.front().intervals.back();
 hot.coefficients[7]=1000;
 hot.coefficients[8]=2;
 for(auto mode:{SegmentMode::hp,SegmentMode::uv,SegmentMode::ps,SegmentMode::vs}){
  auto p=hp();p.mode=mode;
  const bool volume=mode==SegmentMode::uv || mode==SegmentMode::vs;
  const bool entropy=mode==SegmentMode::ps || mode==SegmentMode::vs;
  if(volume){p.pressure_Pa=0;p.volume_m3=gas_constant*1000/standard_pressure;}
  p.target_energy_J=gas_constant*(volume?2000:3000);
  p.target_entropy_J_per_K=gas_constant*(2.5*std::log(1000.)+1);
  const auto result=execute_segment_search({p},500,1500,cat);
  const auto& point=result.points.at(0);
  require(!result.roots && point.segments.size()==2,"jump created a spurious root");
  const auto& left=point.segments[0].unmatched_endpoints;
  const auto& right=point.segments[1].unmatched_endpoints;
  require(left && right && left->upper_K==std::nextafter(1000.,500.) &&
          right->lower_K==std::nextafter(1000.,1500.),"missing verified probes either side of join");
  const double target=entropy?p.target_entropy_J_per_K:p.target_energy_J;
  const double delta=gas_constant*(entropy?1:500);
  require(std::abs(left->upper_SI-(target-delta))<1e-8 &&
          std::abs(right->lower_SI-(target+delta))<1e-8,"wrong endpoint properties");
  require(point.boundaries.at(1).unmatched_property_SI &&
          std::abs(*point.boundaries.at(1).unmatched_property_SI-right->lower_SI)<1e-8,"wrong table at exact NASA join");
 }
}
void uv_and_partial(){
 const std::vector<Species> cat{{"H",{0,1,0,0},false,{interval(500,1500)},false,0,"fixture"}};
 auto u=hp();u.mode=SegmentMode::uv;u.pressure_Pa=0;u.volume_m3=.1;u.target_energy_J=1.5*gas_constant*1000;
 auto bad=u;bad.index=1;bad.input_error="invalid composition";
 const auto result=execute_segment_search({bad,u},500,1500,cat);
 require(result.plan.points[0].error==bad.input_error && result.points[0].segments.empty(),"bad series point lost");
 const auto& a=result.points[1].segments[0];require(a.status==SegmentAttemptStatus::root && a.uv,"UV root missing");
 require(std::abs(a.uv->tv_result.temperature_K-1000)<.001,"analytical UV root mismatch");
 require(std::abs(a.uv->internal_energy_residual_J)<=1.0001e-8*a.uv->energy_scale_J,"UV energy residual");
 auto outside=u;outside.target_energy_J=1e9;
 const auto failed=execute_segment_search({outside},500,1500,cat);
 require(failed.roots==0 && failed.points[0].segments[0].status==SegmentAttemptStatus::failed,"unbracketed case falsely succeeds");
 require(failed.points[0].segments[0].reason.find("bracket")!=std::string::npos && failed.unverified,"unbracketed case lost reason or global uncertainty");
}
void ion_and_condensate(){
 auto cp=interval(500,1500);
 const std::vector<Species> plasma{{"H",{0,1,0,0},false,{cp},false,0,"fixture"},
   {"H+",{0,1,0,0},false,{cp},false,0,"fixture",1},{"e-",{},false,{cp},false,0,"fixture",-1}};
 auto p=hp();p.ionized=true;p.fixed_species={{"e-",.25}};p.target_energy_J=3.125*gas_constant*1000;
 const auto ion=execute_segment_search({p},500,1500,plasma);
 require(ion.roots==1 && ion.points[0].segments[0].hp,"ionized fixed HP failed");
 const auto& state=ion.points[0].segments[0].hp->tp_result;
 require(state.ionized && std::abs(state.temperature_K-1000)<.001 && std::abs(state.charge_residual_mol)<1e-10,"ionized HP balance or T");
 require(std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="e-"&&a.moles==.25;}),"fixed electron omitted");
 auto ion_uv=p;ion_uv.mode=SegmentMode::uv;ion_uv.pressure_Pa=0;ion_uv.volume_m3=.1;ion_uv.target_energy_J=1.875*gas_constant*1000;
 const auto ion_volume=execute_segment_search({ion_uv},500,1500,plasma);
 require(ion_volume.roots==1 && ion_volume.points[0].segments[0].uv,"ionized fixed UV failed");
 const auto& tv=ion_volume.points[0].segments[0].uv->tv_result;
 require(tv.ionized && std::abs(tv.temperature_K-1000)<.001 && std::abs(tv.charge_residual_mol)<1e-10,"ionized UV balance or T");
 require(std::any_of(tv.amounts.begin(),tv.amounts.end(),[](const Amount& a){return a.name=="e-"&&a.moles==.25;}),"UV fixed electron omitted");
 auto with_argon=plasma;
 with_argon.push_back({"H2+",{0,2,0,0},false,{cp},false,0,"fixture",1});
 with_argon.push_back({"H-",{0,1,0,0},false,{cp},false,0,"fixture",-1});
 with_argon.push_back({"Ar",{},false,{cp},false,0,"fixture"});
 with_argon.back().atoms[*element_index("Ar")]=1;
 auto trace=p;trace.element_moles[*element_index("Ar")]=1;trace.fixed_species={{"H+",1e-6},{"e-",1e-6},{"Ar",1}};
 Request trace_ref{1000,standard_pressure,trace.element_moles,{"H","H2+","H-"},true};trace_ref.fixed_species=trace.fixed_species;
 trace.target_energy_J=solve(trace_ref,with_argon).properties.enthalpy_J;
 const auto trace_result=execute_segment_search({trace},500,1500,with_argon);
 require(trace_result.roots==1 && trace_result.points[0].segments[0].hp,"equal trace ions with exhausted Ar failed");
 require(trace_result.plan.points[0].remaining_moles[*element_index("Ar")]==0,"fixed Ar was not exhausted");
 const auto& trace_state=trace_result.points[0].segments[0].hp->tp_result;
 require(std::abs(trace_state.temperature_K-1000)<.001 && std::abs(trace_state.charge_residual_mol)<1e-12,"trace ion balance or temperature");
 for(const auto& fixed:trace.fixed_species)require(std::any_of(trace_state.amounts.begin(),trace_state.amounts.end(),[&](const Amount& a){return a.name==fixed.first && a.moles==fixed.second;}),"trace fixed amount omitted");
 auto solid=cp;solid.coefficients[7]=-1000;solid.coefficients[8]=-1;
 const std::vector<Species> gas_and_solid{{"H",{0,1,0,0},false,{cp},false,0,"fixture"},
    {"H(cr)",{0,1,0,0},true,{solid},false,0,"fixture"}};
 auto uv=hp();uv.mode=SegmentMode::uv;uv.pressure_Pa=0;uv.volume_m3=.1;uv.target_energy_J=1.5*gas_constant*1400;
 Request target{1400,0,uv.element_moles,{"H","H(cr)"},false,uv.volume_m3};
 auto target_state=solve(target,gas_and_solid);
 require(std::none_of(target_state.amounts.begin(),target_state.amounts.end(),[](const Amount& a){return a.condensed&&a.moles>0;}),"UV target was not gas only");
 // A caller can mutate an unrelated plan, but executor has no plan input and
 // must reconstruct the catalog coverage rather than trusting that object.
 auto forged=plan_temperature_segments({uv},500,1500,gas_and_solid);
 forged.points[0].species.erase(std::remove_if(forged.points[0].species.begin(),forged.points[0].species.end(),[](const SegmentSpeciesInfo& s){return s.condensed;}),forged.points[0].species.end());
 const auto phase=execute_segment_search({uv},500,1500,gas_and_solid);
 require(phase.points[0].segments[0].uv && phase.points[0].segments[0].status==SegmentAttemptStatus::root,"UV gas root with condensed probe missing");
 const auto& gas_root=*phase.points[0].segments[0].uv;
 require(!gas_root.tv_result.gas_only_condensed_volume_ignored && std::any_of(gas_root.warnings.begin(),gas_root.warnings.end(),[](const std::string& w){return w.find("search probe")!=std::string::npos;}),"UV condensed probe warning missing");
 Request condensed_target{500,0,uv.element_moles,{"H","H(cr)"},false,uv.volume_m3};
 auto liquid_state=solve(condensed_target,gas_and_solid);
 require(std::any_of(liquid_state.amounts.begin(),liquid_state.amounts.end(),[](const Amount& a){return a.condensed&&a.moles>0;}),"condensed fixture inactive");
 auto liquid_uv=uv;liquid_uv.target_energy_J=liquid_state.properties.enthalpy_J-liquid_state.pressure_Pa*liquid_uv.volume_m3;
 const auto liquid_result=execute_segment_search({liquid_uv},500,1500,gas_and_solid);
 const auto& boundary=liquid_result.points[0].boundaries[0];
 require(boundary.status==SegmentAttemptStatus::root && boundary.state && boundary.state->gas_only_condensed_volume_ignored && boundary.reason.find("volume is neglected")!=std::string::npos,"UV condensed boundary model missing");
 const auto boundary_report=segment_report_json(liquid_result);
 require(boundary_report.find("\"volume_model\":\"gas_only_condensed_volume_ignored\"")!=std::string::npos && boundary_report.find("condensed phase volume is neglected")!=std::string::npos,"UV condensed boundary JSON lost approximation");
 auto fixed_condensed=liquid_uv;fixed_condensed.fixed_species={{"H(cr)",.1}};
 const auto forbidden=execute_segment_search({fixed_condensed},500,1500,gas_and_solid);
 require(forbidden.roots==0 && std::none_of(forbidden.points[0].boundaries.begin(),forbidden.points[0].boundaries.end(),[](const SegmentBoundaryAttempt& a){return bool(a.state);}),"UV FIX condensed phase accepted");
 require(std::any_of(phase.plan.points[0].species.begin(),phase.plan.points[0].species.end(),[](const SegmentSpeciesInfo& s){return s.name=="H(cr)";}),"canonical plan silently omitted phase");
}
void output_limits_preserve_invariants(){
 bool reached_late_limit=false;
 for(std::size_t n=256;n<100000;n+=64) {
  SegmentExecutionLimits limits;limits.max_estimated_output_bytes=n;
  std::optional<SegmentExecution> value;
  try {value=execute_segment_search({hp()},500,1500,data(),limits);}catch(const std::exception&){continue;}
  const auto& r=*value;std::size_t roots=0;
  for(const auto& p:r.points)for(const auto& a:p.segments){
   require((a.status==SegmentAttemptStatus::root)==bool(a.hp || a.uv),"result/status mismatch at output limit");
   if(a.status==SegmentAttemptStatus::root)++roots;
  }
  require(roots==r.roots,"root count inconsistent after output limit");
  if(r.probes>0 && r.stop_reason.find("Output memory limit")!=std::string::npos)reached_late_limit=true;
 }
 require(reached_late_limit,"did not exercise output limit after a probe");
}
void partial_segments_and_missing_phase(){
 auto gas=interval(500,1500);auto solid=interval(500,1000);solid.coefficients[8]=-100;
 const std::vector<Species> catalog{{"H",{0,1,0,0},false,{gas},false,0,"fixture"},
   {"H(cr)",{0,1,0,0},true,{solid},false,0,"fixture"}};
 auto p=hp();p.target_energy_J=2.5*gas_constant*1300;p.coordinates={{"I",p.target_energy_J}};
 auto bad=p;bad.index=1;bad.input_error="invalid composition";
 const auto result=execute_segment_search({p,bad},500,1500,catalog);
 require(result.roots==1 && result.points[0].segments.size()==2,"partial segments lost");
 require(result.points[0].segments[0].status==SegmentAttemptStatus::failed,"failed first segment was bridged");
 const auto& root=result.points[0].segments[1];require(root.hp && root.status==SegmentAttemptStatus::root,"later independent root missing");
 require(std::abs(root.hp->tp_result.temperature_K-1300)<.001,"later segment root incorrect");
 require(std::any_of(root.hp->warnings.begin(),root.hp->warnings.end(),[](const std::string& w){return w.find("Unavailable in this segment")!=std::string::npos && w.find("H(cr)")!=std::string::npos;}),"root omits missing phase warning");
 require(result.plan.points[1].error==bad.input_error && result.points[1].segments.empty(),"bad series point lost");
}
void zirconium_reference(){
 SegmentPointInput p;p.pressure_Pa=standard_pressure;p.element_moles[*element_index("Zr")]=.1;p.element_moles[*element_index("O")]=2;
 // Frozen numerical energy for the pinned NASA9 mixture. The independent
 // Cantera 3.2 VCS amounts below validate this local model at 3500 K.
 p.target_energy_J=152655.55884543445;
 const auto result=execute_segment_search({p},3400,3600,nasa_species());
 require(result.unverified && result.roots==1,"Zr/O local root missing");
 const HPResult* root=nullptr;for(const auto& a:result.points[0].segments)if(a.hp)root=&*a.hp;
 require(root && std::abs(root->tp_result.temperature_K-3500)<.02,"Zr/O reference temperature");
 auto amount=[&](const std::string& name){for(const auto& a:root->tp_result.amounts)if(a.name==name)return a.moles;throw std::runtime_error("missing Zr/O species");};
 require(std::abs(amount("O2")-.6834983606604751)<1e-8,"Zr/O oxygen versus Cantera");
 require(std::abs(amount("ZrO2(L)")-.08655281391333859)<1e-8,"Zr/O liquid versus Cantera");
 require(std::any_of(root->warnings.begin(),root->warnings.end(),[](const std::string& w){return w.find("Unavailable in this segment")!=std::string::npos && w.find("ZrO2(III)")!=std::string::npos;}),"Zr/O omitted unavailable phase warning");
}
void ionized_uv_condensed_reference(){
 const auto job=parse_dos("<Ion>V=.0583,U=0,[Zr]=1,[O]=2;");
 SegmentPointInput p;p.mode=SegmentMode::uv;p.element_moles=job.elements;p.volume_m3=.0583;p.target_energy_J=0;p.ionized=true;
 const auto result=execute_segment_search({p},2983.000001,5999.999999,nasa_species());
 const UVResult* root=nullptr;for(const auto& a:result.points[0].segments)if(a.uv)root=&*a.uv;
 require(result.unverified && root,"ionized UV zirconium root missing");
 const auto& state=root->tv_result;
 require(std::abs(state.temperature_K-5785.91567)<.1 && state.gas_only_condensed_volume_ignored,"ionized UV temperature or volume model");
 require(std::abs(state.properties.ideal_gas_volume_m3-.0583)<1e-10 && std::abs(state.charge_residual_mol)<1e-9 && std::abs(root->internal_energy_residual_J)<=1.0001e-8*root->energy_scale_J,"ionized UV EOS, charge or energy");
 require(std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="ZrO2(L)" && a.moles>0;}) && std::any_of(root->warnings.begin(),root->warnings.end(),[](const std::string& w){return w.find("volume is neglected")!=std::string::npos;}),"ionized UV liquid or warning missing");
 p.excluded_species={"e-"};const auto no_electron=execute_segment_search({p},2983.000001,5999.999999,nasa_species());
 require(no_electron.roots==0,"ionized UV accepted missing electron");
}
void fixed_and_excluded(){
 auto cat=data();cat[0].intervals={interval(500,1500)};
 cat.push_back({"H2",{0,2,0,0},false,{interval(500,1500)},false,0,"fixture"});
 auto p=hp();p.fixed_species={{"H2",.1}};
 Request q{900,standard_pressure,p.element_moles,{"H"}};q.fixed_species=p.fixed_species;
 p.target_energy_J=solve(q,cat).properties.enthalpy_J;
 auto out=execute_segment_search({p},500,1500,cat);
 require(out.roots==1 && out.points[0].segments[0].hp,"fixed HP failed");
 const auto& state=out.points[0].segments[0].hp->tp_result;
 require(std::abs(state.temperature_K-900)<.001,"fixed HP temperature mismatch");
 require(std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="H2" && a.moles==.1;}),"fixed amount lost");
 p.fixed_species.clear();p.excluded_species={"H2"};p.target_energy_J=2.5*gas_constant*800;
 out=execute_segment_search({p},500,1500,cat);
 require(out.roots==1 && std::none_of(out.points[0].segments[0].hp->tp_result.amounts.begin(),out.points[0].segments[0].hp->tp_result.amounts.end(),[](const Amount& a){return a.name=="H2";}),"DEL species included");
}
void exact_boundaries(){
 const std::vector<Species> cat{{"H",{0,1,0,0},false,{interval(500,1000),interval(1000,1500)},false,0,"fixture"}};
 auto p=hp();p.target_energy_J=2.5*gas_constant*1000;
 const auto result=execute_segment_search({p},500,1500,cat);
 require(result.points[0].boundaries.size()==3,"boundary attempts missing");
 const auto& middle=result.points[0].boundaries[1];
 require(middle.status==SegmentAttemptStatus::root && middle.state && middle.state->temperature_K==1000,"exact HP boundary missed");
 require(std::abs(middle.residual_J)<=1e-8*middle.energy_scale_J && middle.reason.find("duplicate")!=std::string::npos,"boundary tolerance or duplicate warning missing");
 require(result.points[0].segments[0].hp || result.points[0].segments[1].hp,"nearby root not retained");
 auto u=p;u.mode=SegmentMode::uv;u.pressure_Pa=0;u.volume_m3=.1;u.target_energy_J=1.5*gas_constant*1000;
 const auto volume=execute_segment_search({u},500,1500,cat);
 require(volume.points[0].boundaries[1].state && volume.points[0].boundaries[1].status==SegmentAttemptStatus::root,"exact UV boundary missed");
 require(std::abs(volume.points[0].boundaries[1].residual_J)<=1e-8*volume.points[0].boundaries[1].energy_scale_J,"UV boundary residual");
 p.target_energy_J=2.5*gas_constant*1100;
 const auto other=execute_segment_search({p},500,1500,cat);
 require(other.points[0].boundaries[1].status==SegmentAttemptStatus::failed && !other.points[0].boundaries[1].state,"nonmatching boundary accepted");
 auto fixed_cat=cat;fixed_cat.push_back({"H2",{0,2,0,0},false,{interval(500,900)},false,0,"fixture"});
 auto fixed=p;fixed.fixed_species={{"H2",.1}};
 const auto unavailable=execute_segment_search({fixed},500,1500,fixed_cat);
 const auto& plans=unavailable.plan.points[0].boundaries;std::size_t missing=0;while(missing<plans.size() && plans[missing].temperature_K!=1000)++missing;
 require(missing<plans.size() && unavailable.points[0].boundaries[missing].status==SegmentAttemptStatus::unverified && !unavailable.points[0].boundaries[missing].state,"unavailable fixed boundary accepted");
 SegmentExecutionLimits limits;limits.max_results=1;p.target_energy_J=2.5*gas_constant*1000;
 const auto capped=execute_segment_search({p},500,1500,cat,limits);
 require(capped.roots==1 && capped.stop_reason.find("result limit")!=std::string::npos && capped.points[0].boundaries[1].status==SegmentAttemptStatus::unverified,"boundary result cap failed");
 auto reversed=cat;std::reverse(reversed[0].intervals.begin(),reversed[0].intervals.end());
 const auto unordered=execute_segment_search({p},500,1500,reversed);
 require(unordered.points[0].boundaries[1].status==SegmentAttemptStatus::failed && !unordered.points[0].boundaries[1].state && unordered.points[0].boundaries[1].reason.find("unordered")!=std::string::npos,"unordered boundary intervals accepted");
 auto overlapping=cat;overlapping[0].intervals={interval(500,1100),interval(1000,1500)};
 const auto overlap=execute_segment_search({p},500,1500,overlapping);
 const auto& overlap_plan=overlap.plan.points[0].boundaries;std::size_t overlap_index=0;
 while(overlap_index<overlap_plan.size() && overlap_plan[overlap_index].temperature_K!=1000)++overlap_index;
 require(overlap_index<overlap_plan.size() && overlap.points[0].boundaries[overlap_index].status==SegmentAttemptStatus::failed && !overlap.points[0].boundaries[overlap_index].state && overlap.points[0].boundaries[overlap_index].reason.find("Ambiguous")!=std::string::npos,"overlapping boundary intervals accepted");
 auto discontinuous=cat;discontinuous[0].intervals={interval(500,1000),interval(1000,1500,-200)};
 const auto upper_energy=nasa_properties(discontinuous[0],1000).h_J_mol;
 require(std::abs(upper_energy-2.5*gas_constant*1000)>100,"fixture must distinguish upper and lower polynomials");
 auto upper=p;upper.target_energy_J=upper_energy;
 const auto upper_result=execute_segment_search({upper},500,1500,discontinuous);
 const auto& upper_boundary=upper_result.points[0].boundaries[1];
 require(upper_boundary.status==SegmentAttemptStatus::root && upper_boundary.state && std::abs(upper_boundary.state->properties.enthalpy_J-upper_energy)<1e-8,"shared boundary did not use upper polynomial");
 auto cp=interval(500,1500);
 const std::vector<Species> ions{{"H",{0,1,0,0},false,{cp},false,0,"fixture"},{"H+",{0,1,0,0},false,{cp},false,0,"fixture",1},{"H-",{0,1,0,0},false,{cp},false,0,"fixture",-1},{"e-",{},false,{cp},false,0,"fixture",-1}};
 auto ion=hp();ion.ionized=true;ion.fixed_species={{"e-",.25}};ion.excluded_species={"H-"};
 Request ion_ref{1000,standard_pressure,ion.element_moles,{"H","H+"},true};ion_ref.fixed_species=ion.fixed_species;
 ion.target_energy_J=solve(ion_ref,ions).properties.enthalpy_J;
 const auto ion_out=execute_segment_search({ion},500,1000,ions);
 const auto& ion_boundary=ion_out.points[0].boundaries.back();
 require(ion_boundary.status==SegmentAttemptStatus::root && ion_boundary.state && ion_boundary.state->ionized,"ionized boundary root missing");
 require(std::any_of(ion_boundary.state->amounts.begin(),ion_boundary.state->amounts.end(),[](const Amount& a){return a.name=="e-"&&a.moles==.25;}) && std::none_of(ion_boundary.state->amounts.begin(),ion_boundary.state->amounts.end(),[](const Amount& a){return a.name=="H-";}),"ionized boundary FIX/DEL lost");
}
}
void entropy_modes(){
 const std::vector<Species> cat{{"H",{0,1,0,0},false,{interval(500,1000),interval(1000,1500)},false,0,"fixture"},{"H2",{0,2,0,0},false,{interval(500,1000)},false,0,"fixture"}};
 auto p=hp();p.mode=SegmentMode::ps;p.target_entropy_J_per_K=solve(Request{1200,standard_pressure,p.element_moles,{"H"}},cat).properties.entropy_J_per_K;
 const auto result=execute_segment_search({p},500,1500,cat);
 require(result.unverified && result.roots>0 && result.points[0].segments[1].ps && std::abs(result.points[0].segments[1].ps->tp_result.temperature_K-1200)<.01,"PS local root missing");
 p.target_entropy_J_per_K=solve(Request{1000,standard_pressure,p.element_moles,{"H","H2"}},cat).properties.entropy_J_per_K;
 const auto exact=execute_segment_search({p},500,1500,cat);
 require(exact.points[0].boundaries[1].state && exact.points[0].boundaries[1].status==SegmentAttemptStatus::root,"PS exact boundary missing");
 p.mode=SegmentMode::vs;p.volume_m3=.1;p.pressure_Pa=0;
 p.target_entropy_J_per_K=solve(Request{1000,0,p.element_moles,{"H","H2"},false,.1},cat).properties.entropy_J_per_K;
 const auto volume=execute_segment_search({p},500,1500,cat);
 require(volume.points[0].boundaries[1].state && volume.points[0].boundaries[1].status==SegmentAttemptStatus::root,"VS exact boundary missing");
 for(const auto mode:{SegmentMode::ps,SegmentMode::vs})for(const double unused:{std::numeric_limits<double>::quiet_NaN(),1e300}) {
  auto x=p;x.mode=mode;x.pressure_Pa=mode==SegmentMode::ps?standard_pressure:0;x.target_energy_J=unused;
  Request q{1000,x.pressure_Pa,x.element_moles,{"H","H2"}};if(mode==SegmentMode::vs)q.volume_m3=.1;
  x.target_entropy_J_per_K=solve(q,cat).properties.entropy_J_per_K;
  const auto checked=execute_segment_search({x},500,1500,cat);
  require(checked.points[0].boundaries[1].status==SegmentAttemptStatus::root,"unused energy influenced entropy boundary");
 }
 SegmentExecutionLimits limits;limits.max_probes=1;const auto capped=execute_segment_search({p},500,1500,cat,limits);
 require(capped.probes==1 && capped.roots==0 && capped.stop_reason.find("Probe limit")!=std::string::npos,"entropy probe cap ignored");
 const auto cp=interval(500,1500);auto solid=cp;solid.coefficients[7]=-1000;solid.coefficients[8]=-1;
 std::vector<Species> phases{{"H",{0,1,0,0},false,{cp},false,0,"fixture"},{"H(cr)",{0,1,0,0},true,{solid},false,0,"fixture"},{"Ar",{},false,{cp},false,0,"fixture"}};phases.back().atoms[*element_index("Ar")]=1;
 for(const auto mode:{SegmentMode::ps,SegmentMode::vs}) {
  auto x=hp();x.mode=mode;x.element_moles[*element_index("Ar")]=1;if(mode==SegmentMode::vs){x.pressure_Pa=0;x.volume_m3=.1;}
  const auto bad=execute_segment_search({x},500,1500,phases);
  if(bad.points[0].segments[0].reason.find("gas-only")==std::string::npos)throw std::runtime_error("entropy segment reason: "+bad.points[0].segments[0].reason);
  require(bad.points[0].segments[0].status==SegmentAttemptStatus::failed && bad.points[0].segments[0].reason.find("gas-only")!=std::string::npos,"entropy active condensed segment not rejected");
  require(bad.points[0].boundaries[0].status==SegmentAttemptStatus::failed && bad.points[0].boundaries[0].reason.find("gas-only")!=std::string::npos,"entropy active condensed boundary not rejected");
  x.allow_condensed_entropy=true;
  for(double t:{500.,520.,610.}) {
   Request q{t,x.pressure_Pa,x.element_moles,{"H","H(cr)","Ar"}};
   if(mode==SegmentMode::vs)q.volume_m3=x.volume_m3;
   const auto direct=solve(q,phases);
   x.target_entropy_J_per_K=direct.properties.entropy_J_per_K;
   const auto calculated=execute_segment_search({x},500,1500,phases);
   const auto& point=calculated.points.at(0);
   const auto& interior=point.segments.at(0);
   const auto& boundary=point.boundaries.at(0);
   require((t==500 ? boundary.status : interior.status)==SegmentAttemptStatus::root,"missing condensed entropy root");
   const auto& state=t==500 ? boundary.state.value() :
       mode==SegmentMode::vs ? interior.vs.value().tv_result : interior.ps.value().tp_result;
   require(std::abs(state.temperature_K-t)<.001,"incorrect condensed entropy temperature");
   // The pure phase saturates at p_H/p0=exp(1-1000/T). At 610 K
   // the gas alone is undersaturated in both ensembles.
   const bool active=t<610.;
   require(state.gas_only_condensed_volume_ignored==(mode==SegmentMode::vs && active),"wrong condensed volume flag");
   require(std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.condensed && a.moles>0;})==active,
           "wrong phase in entropy search");
  }
  if(mode==SegmentMode::vs) {
   // A fixed gas does not prevent a different species from condensing.
   x.fixed_species={{"Ar",1.}};
   Request q{520,0,x.element_moles,{"H","H(cr)"},false,x.volume_m3,x.fixed_species};
   const auto state=solve(q,phases);
   x.target_entropy_J_per_K=state.properties.entropy_J_per_K;
   const auto search=execute_segment_search({x},500,1500,phases);
   const auto& segment=search.points[0].segments[0];
   require(segment.vs && std::abs(segment.vs->tv_result.temperature_K-520)<.001 &&
           segment.vs->tv_result.gas_only_condensed_volume_ignored,"fixed gas and free condensate in V,S");
   x.fixed_species={{"H(cr)",.1}};
   const auto rejected=execute_segment_search({x},500,1500,phases);
   require(!rejected.plan.points[0].error.empty() && !rejected.roots,"V,S must still reject a fixed condensate");
  }
 }
 const std::vector<Species> ions{{"H",{0,1,0,0},false,{cp},false,0,"fixture"},{"H+",{0,1,0,0},false,{cp},false,0,"fixture",1},{"H-",{0,1,0,0},false,{cp},false,0,"fixture",-1},{"e-",{},false,{cp},false,0,"fixture",-1}};
 for(const auto mode:{SegmentMode::ps,SegmentMode::vs}) {
  auto x=hp();x.mode=mode;x.ionized=true;x.fixed_species={{"e-",.25}};x.excluded_species={"H-"};
  if(mode==SegmentMode::vs){x.pressure_Pa=0;x.volume_m3=.1;}
  Request q{1000,x.pressure_Pa,x.element_moles,{"H","H+"},true};if(mode==SegmentMode::vs)q.volume_m3=.1;q.fixed_species=x.fixed_species;
  x.target_entropy_J_per_K=solve(q,ions).properties.entropy_J_per_K;
  const auto ion=execute_segment_search({x},500,1000,ions);const auto& boundary=ion.points[0].boundaries.back();
  require(boundary.status==SegmentAttemptStatus::root && boundary.state && boundary.state->ionized,"entropy ion boundary missing");
  require(std::any_of(boundary.state->amounts.begin(),boundary.state->amounts.end(),[](const Amount& a){return a.name=="e-"&&a.moles==.25;}) && std::none_of(boundary.state->amounts.begin(),boundary.state->amounts.end(),[](const Amount& a){return a.name=="H-";}),"entropy ion FIX/DEL lost");
 }
 const std::vector<Species> single{{"H",{0,1,0,0},false,{cp},false,0,"fixture"}};
 for(const auto mode:{SegmentMode::ps,SegmentMode::vs}) {
  auto x=hp();x.mode=mode;if(mode==SegmentMode::vs){x.pressure_Pa=0;x.volume_m3=.1;}
  Request q{1000,x.pressure_Pa,x.element_moles,{"H"}};if(mode==SegmentMode::vs)q.volume_m3=.1;
  x.target_entropy_J_per_K=solve(q,single).properties.entropy_J_per_K;
  SegmentExecutionLimits cap;cap.max_probes=3;const auto interrupted=execute_segment_search({x},500,1500,single,cap);
  require(interrupted.probes==3 && interrupted.roots==0 && interrupted.stop_reason.find("Probe limit")!=std::string::npos,"entropy finish probe escaped cap");
  cap.max_probes=5;const auto retained=execute_segment_search({x},500,1500,single,cap);
  require(retained.probes==5 && retained.roots==1 && retained.stop_reason.find("Probe limit")!=std::string::npos,"entropy root lost after cap");
 }
}
void entropy_bracket_search(){
 const auto job=parse_dos("<Noion>P=.1,T=5000,[Zr]=.1,[O]=2;");const auto& cat=nasa_species();
 const auto names=automatic_candidates(job.elements,5000,5000,false,cat);
 const auto reference=solve(Request{5000,100000,job.elements,names},cat);
 SegmentPointInput p;p.element_moles=job.elements;p.pressure_Pa=100000;p.mode=SegmentMode::ps;p.target_entropy_J_per_K=reference.properties.entropy_J_per_K;
 const auto out=execute_segment_search({p},2500,6000,cat);
 bool found=false;for(const auto& a:out.points[0].segments)if(a.ps && std::abs(a.ps->tp_result.temperature_K-5000)<.1){found=true;bool explanation=false;for(const auto& w:a.ps->warnings)explanation|=w.find("Partial search: original bracket")!=std::string::npos && w.find("Skipped ")!=std::string::npos && w.find("unverified")!=std::string::npos;require(explanation,"partial PS bracket provenance lost");}
 require(found,"partial PS search missed gas solution");
 p.mode=SegmentMode::vs;p.volume_m3=reference.properties.ideal_gas_volume_m3;p.pressure_Pa=0;
 const auto volume=execute_segment_search({p},2500,6000,cat);
 found=false;for(const auto& a:volume.points[0].segments)if(a.vs && std::abs(a.vs->tv_result.temperature_K-5000)<.1)found=true;
 require(found,"partial VS search missed gas solution");
 SegmentExecutionLimits limits;limits.max_probes=2;const auto limited=execute_segment_search({p},2500,6000,cat,limits);
 require(limited.probes==2 && limited.stop_reason.find("Probe limit")!=std::string::npos,"partial search probe budget lost");
 require(limited.points[0].segments[0].status==SegmentAttemptStatus::unverified && limited.points[0].segments[0].reason.find("Skipped ")!=std::string::npos,"probe limit lost skipped diagnostics");
}
int main(){try{fixed_volume_phases();pure_phase_hp();pure_phase_ps();ionized_pure_phase();two_pure_condensates();two_roots_and_limits();unmatched_joins();uv_and_partial();ion_and_condensate();output_limits_preserve_invariants();partial_segments_and_missing_phase();zirconium_reference();ionized_uv_condensed_reference();fixed_and_excluded();exact_boundaries();entropy_modes();entropy_bracket_search();}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}return 0;}
