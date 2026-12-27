#include "shock_velocity.hpp"
#include "command.hpp"
#include "dos_report.hpp"
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
template<class F> void reject(F f){bool ok=false;try{f();}catch(const std::runtime_error&){ok=true;}check(ok,"invalid case accepted");}
void check_ionized_overlay() {
 const auto job=parse_dos("<Ion<Shock<Incomp>P=.1,I=600,V=2.5,WS=500,[He]=1,[H]=2,[O]=1;\n"
                          "He,200,6000,45,5,0,0,0,0,0,0;\nEND");
 DosOptions options;options.shock_temperature_auto=true;
 const auto report=execute_dos(job,options,nasa_species());
 const auto& point=report.points.at(0);
 check(bool(point.shock_segment_search),"missing automatic Incomp WS segments");
 unsigned found=0;
 for(const auto& part:point.shock_segment_search->attempts)if(part.status==ShockSegmentStatus::found) {
  ++found;
  const auto& state=part.result.value().state;
  // Independent PS scan solving (P-P0)*(V0-V)=500^2 on the compression side.
  check(part.expansion_edges && state.tp_result.ionized && !state.expansion &&
        std::abs(state.tp_result.pressure_Pa-1210067.068)<.1 &&
        std::abs(state.tp_result.temperature_K-3335.225033)<.001 &&
        std::abs(state.particle_velocity_jump_m_s-500)<.0001,"He/H/O Incomp WS compression branch");
 }
 check(found==1,"lost or duplicated He/H/O Incomp WS root");
}
void check_first_compression_interval() {
 // PS=.3 gives this velocity for K. Rounding (u/v)*u instead of
 // (u*u)/v puts the first sample exactly on the rejected boundary.
 const auto job=parse_dos("<Noion<Shock>P=.1,I=1000,V=2.5,WS=706.44223211262533,(100%K),FIX=K-.1,DEL=K2;");
 DosOptions options;options.shock_temperature_auto=true;
 const auto report=execute_dos(job,options,nasa_species());
 const auto& point=report.points.at(0);
 check(point.partial_shock && point.shock_result && point.shock_velocity_result,"WS lost first pressure interval");
 const auto& solution=*point.shock_velocity_result;
 const double u=solution.target_velocity_jump_m_s;
 const double lower=100000+u*u/2.5;
 check(solution.scanned_pressure_range_Pa &&
       solution.scanned_pressure_range_Pa->front()>lower &&
       solution.requested_pressure_bracket_Pa.front()==solution.scanned_pressure_range_Pa->front(),
       "first WS bracket must start strictly above the compression bound");
 const auto& state=*point.shock_result;
 check(std::abs(state.tp_result.pressure_Pa-300000)<.1 &&
       std::abs(state.tp_result.temperature_K-1694.70848)<.001 &&
       std::abs(state.particle_velocity_jump_m_s-u)<.0001 &&
       std::abs(state.hugoniot_residual_J_kg)<.01,"WS did not recover the PS state");
}
int main(){try{
 check_ionized_overlay();
 check_first_compression_interval();
 Interval i{200,2000,{}};i.coefficients[2]=2.5;Species h{"H",{0,1,0,0},false,{i},false,0,"analytic"};std::vector<Species>d{h};ElementVector e{};e[1]=1;const double mol=1/(*element_basis_kg(e));e[1]=mol;
 const double p=100000,T=300,v=mol*gas_constant*T/p,I=2.5*mol*gas_constant*T,du=std::sqrt(100000*v/3);
 ShockRequest q{p,I,v,0,300,600,e,{"H"},false};ShockVelocityRequest r{q,du,150000,260000};auto x=solve_shock_velocity(r,d);
 check(std::abs(x.state.tp_result.pressure_Pa/200000-1)<1e-6,"pressure");check(std::abs(x.state.tp_result.temperature_K-400)<1e-3,"temperature");
 check(x.requested_pressure_bracket_Pa[0]==150000 && x.requested_pressure_bracket_Pa[1]==260000 &&
       x.final_pressure_bracket_Pa[0]>=150000 && x.final_pressure_bracket_Pa[1]<=260000 &&
       (x.final_pressure_bracket_Pa[0]>150000 || x.final_pressure_bracket_Pa[1]<260000) &&
       x.final_pressure_bracket_Pa[0]<=x.state.tp_result.pressure_Pa && x.final_pressure_bracket_Pa[1]>=x.state.tp_result.pressure_Pa,
       "requested and final pressure brackets");
 check(std::abs(x.state.particle_velocity_jump_m_s/du-1)<1e-7,"velocity");check(std::abs(x.state.hugoniot_residual_J_kg)<1e-8*x.state.energy_scale_J_kg,"energy");
 check(!x.scanned_pressure_range_Pa,"manual search falsely reported an automatic scan");
 const auto automatic=solve_shock_velocity_auto(q,du,d);
 check(std::abs(automatic.state.tp_result.pressure_Pa/200000-1)<1e-6,"automatic pressure");
 check(std::abs(automatic.state.particle_velocity_jump_m_s/du-1)<1e-7,"automatic velocity");
 check(automatic.scanned_pressure_range_Pa && (*automatic.scanned_pressure_range_Pa)[0]>p+du*du/v &&
       (*automatic.scanned_pressure_range_Pa)[0]<=automatic.requested_pressure_bracket_Pa[0] &&
       (*automatic.scanned_pressure_range_Pa)[1]>=automatic.requested_pressure_bracket_Pa[1] &&
       (*automatic.scanned_pressure_range_Pa)[1]>automatic.final_pressure_bracket_Pa[1],"automatic scan metadata");
 {
  auto trace=std::make_unique<ShockPressureTrace>();
  const auto strict=solve_shock_velocity_auto_strict(q,du,d,*trace);
  check(std::abs(strict.state.tp_result.pressure_Pa/200000-1)<1e-6,"strict automatic pressure");
  check(trace->count>=35 && trace->count<=trace->probes.size() && trace->dropped==0 && trace->status==ShockPressureStatus::ok,"strict trace size and success");
  auto outside=q;outside.final_pressure_Pa=200000;outside.minimum_K=500;
  bool real_unbracketed=false;try{(void)solve_shock_ps(outside,d);}catch(const ShockEnergyUnbracketed& ex){real_unbracketed=std::string(ex.what())=="Shock energy root is not bracketed";}
  check(real_unbracketed,"unbracketed must originate in the real energy solver");
  double inner=0;for(size_t k=1;k+1<33;++k)if(trace->probes[k-1].status==ShockPressureStatus::ok && trace->probes[k].status==ShockPressureStatus::ok && trace->probes[k+1].status==ShockPressureStatus::ok){inner=trace->probes[k].pressure_Pa;break;}
  check(inner>0,"strict scan needs three adjacent successful probes");
  struct HookReset{~HookReset(){testing::set_shock_pressure_hook({});testing::set_shock_pressure_request_hook({});}} reset;
  {
   // Only the last initial pressure compresses the gas inside 399..401 K.
   auto narrow=q;narrow.minimum_K=399;narrow.maximum_K=401;narrow.allow_expansion_edges=true;
   reject([&]{(void)solve_shock_velocity_auto_strict(narrow,du,d,*trace);});
   check(trace->count==33 && trace->status==ShockPressureStatus::velocity_unbracketed,
         "energy edge refinement without opt-in");
   narrow.refine_energy_edges=true;
   const auto root=solve_shock_velocity_auto_strict(narrow,du,d,*trace);
   check(trace->probes[31].status==ShockPressureStatus::unbracketed &&
         trace->probes[32].status==ShockPressureStatus::ok &&
         trace->probes[33].stage==ShockPressureStage::scan && !trace->dropped &&
         std::abs(root.state.tp_result.temperature_K-400)<.001 &&
         std::abs(root.state.tp_result.pressure_Pa-200000)<.1,"missed narrow energy edge");
   for(auto reason:{CalculationCancelled::Reason::cancelled,CalculationCancelled::Reason::deadline}) {
    unsigned n=0;
    testing::set_shock_pressure_hook([&](ShockPressureStage,double){if(++n==34)throw CalculationCancelled(reason);});
    bool stopped=false;
    try{(void)solve_shock_velocity_auto_strict(narrow,du,d,*trace);}
    catch(const CalculationCancelled& e){stopped=e.reason()==reason;}
    check(stopped && trace->interrupted && trace->count==34 && trace->interruption_reason==reason,
          "interruption during energy edge search was lost");
    testing::set_shock_pressure_hook({});
   }
   // A new pressure bracket still has to pass every interior probe.
   testing::set_shock_pressure_request_hook([](ShockPressureStage stage,ShockRequest& request){
    if(stage==ShockPressureStage::refinement){request.minimum_K=590;request.maximum_K=600;}
   });
   reject([&]{(void)solve_shock_velocity_auto_strict(narrow,du,d,*trace);});
   check(trace->status==ShockPressureStatus::fatal && trace->probes[trace->count-1].stage==ShockPressureStage::refinement,
         "refined pressure bracket crossed a missing energy root");
   testing::set_shock_pressure_request_hook({});
  }
  {
   // Place a real energy root at 400 K with twice the upstream volume.
   const auto expand=[&](ShockRequest& request){
    const double p2=request.final_pressure_Pa,v2=mol*gas_constant*400/p2,v1=.5*v2;
    request.initial_volume_m3_kg=v1;
    request.initial_enthalpy_J_kg=1.5*mol*gas_constant*400-.5*(p+p2)*(v1-v2)+p*v1;
   };
   unsigned sample=0;
   testing::set_shock_pressure_request_hook([&](ShockPressureStage stage,ShockRequest& request){
    if(stage!=ShockPressureStage::scan)return;
    if(++sample==1 || sample==33)expand(request);
    if(sample==2)request.minimum_K=590;
   });
   bool refused=false;
   try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const ShockExpansion&){refused=true;}
   check(refused && trace->status==ShockPressureStatus::fatal && trace->count==1 && !trace->expansion_edges,
         "expansion skipped without opt-in");
   auto edges=q;edges.allow_expansion_edges=true;sample=0;
   const auto result=solve_shock_velocity_auto_strict(edges,du,d,*trace);
   check(trace->status==ShockPressureStatus::ok && trace->expansion_edges==2 &&
         trace->probes[0].status==ShockPressureStatus::expansion && trace->probes[1].status==ShockPressureStatus::unbracketed &&
         trace->probes[32].status==ShockPressureStatus::expansion && std::abs(result.state.tp_result.temperature_K-400)<.001,
         "edge expansions confused with missing energy roots");
   testing::set_shock_pressure_request_hook([&](ShockPressureStage stage,ShockRequest& request){
    if(stage==ShockPressureStage::scan && request.final_pressure_Pa==inner)expand(request);
   });
   reject([&]{(void)solve_shock_velocity_auto_strict(edges,du,d,*trace);});
   check(trace->status==ShockPressureStatus::fatal && !trace->expansion_edges &&
         std::string(trace->error.data()).find("internal failed probe")!=std::string::npos,"interior expansion skipped");
   sample=0;
   testing::set_shock_pressure_request_hook([&](ShockPressureStage,ShockRequest& request){
    if(++sample==1)expand(request);else request.minimum_K=590;
   });
   reject([&]{(void)solve_shock_velocity_auto_strict(edges,du,d,*trace);});
   check(trace->status==ShockPressureStatus::fatal && trace->count==33 && !trace->expansion_edges &&
         std::string(trace->error.data()).find("no successful probes")!=std::string::npos,
         "one expansion and 32 energy misses classified as 33 missing energy roots");
   for(auto stage:{ShockPressureStage::endpoint,ShockPressureStage::refinement}){
    testing::set_shock_pressure_request_hook([&](ShockPressureStage s,ShockRequest& request){if(s==stage)expand(request);});
    refused=false;
    try{(void)solve_shock_velocity_auto_strict(edges,du,d,*trace);}catch(const ShockExpansion&){refused=true;}
    check(refused && trace->status==ShockPressureStatus::fatal && !trace->expansion_edges && trace->count &&
          trace->probes[trace->count-1].stage==stage && trace->probes[trace->count-1].status==ShockPressureStatus::fatal,
          "expansion outside scan was skipped");
   }
   testing::set_shock_pressure_request_hook({});
   for(bool request_hook:{false,true}){
    auto spoof=[](ShockPressureStage,auto&&){throw ShockExpansion("spoofed expansion");};
    if(request_hook)testing::set_shock_pressure_request_hook(spoof);else testing::set_shock_pressure_hook(spoof);
    reject([&]{(void)solve_shock_velocity_auto_strict(edges,du,d,*trace);});
    testing::set_shock_pressure_hook({});testing::set_shock_pressure_request_hook({});
    check(trace->status==ShockPressureStatus::fatal && trace->count==1 && !trace->expansion_edges &&
          trace->probes[0].status==ShockPressureStatus::fatal && std::string(trace->error.data()).find("test hook failed")!=std::string::npos,
          "test hook impersonated an expansion");
   }
  }
  {
   // For this monatomic gas, z=P2/P1 gives V2/V1=(z+5.5)/(4z+1).
   // Compression starts at 1.5, just before the first positive grid sample.
   auto edge=q;edge.allow_expansion_edges=true;edge.initial_enthalpy_J_kg=3.25*p*v;
   constexpr double z=1.503;
   const double target=std::sqrt(p*v*(z-1)*(3*z-4.5)/(4*z+1));
   const auto root=solve_shock_velocity_auto_strict(edge,target,d,*trace);
   check(trace->expansion_edges && !trace->dropped && trace->probes[33].stage==ShockPressureStage::scan &&
         root.requested_pressure_bracket_Pa[0]>1.5*p && root.requested_pressure_bracket_Pa[0]<=z*p &&
         root.requested_pressure_bracket_Pa[1]>=z*p && std::abs(root.state.tp_result.pressure_Pa/(z*p)-1)<1e-7 &&
         std::abs(root.velocity_residual_m_s)<1e-7*target,"missed compression at the expansion edge");
   for(auto reason:{CalculationCancelled::Reason::cancelled,CalculationCancelled::Reason::deadline}) {
    unsigned n=0;
    testing::set_shock_pressure_hook([&](ShockPressureStage,double){if(++n==34)throw CalculationCancelled(reason);});
    bool stopped=false;
    try{(void)solve_shock_velocity_auto_strict(edge,target,d,*trace);}
    catch(const CalculationCancelled& e){stopped=e.reason()==reason;}
    check(stopped && trace->interrupted && trace->count==34 && trace->interruption_reason==reason,
          "interruption during expansion edge search was lost");
    testing::set_shock_pressure_hook({});
   }
   unsigned n=0;
   testing::set_shock_pressure_request_hook([&](ShockPressureStage,ShockRequest& request){
    if(++n==34)request.minimum_K=590;
   });
   reject([&]{(void)solve_shock_velocity_auto_strict(edge,target,d,*trace);});
   check(trace->count==34 && trace->probes[33].status==ShockPressureStatus::unbracketed,
         "expansion edge search crossed an unresolved energy probe");
   testing::set_shock_pressure_request_hook({});
  }
  unsigned scans=0;
  testing::set_shock_pressure_request_hook([&](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan && scans++==0)request.minimum_K=590;});
  (void)solve_shock_velocity_auto_strict(q,du,d,*trace);
  check(trace->probes[0].status==ShockPressureStatus::unbracketed && trace->status==ShockPressureStatus::ok,"strict edge trace");
  testing::set_shock_pressure_request_hook([&](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan && request.final_pressure_Pa==inner)request.minimum_K=590;});
  bool rejected=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const std::runtime_error& ex){rejected=std::string(ex.what()).find("internal failed probe")!=std::string::npos;}
  check(rejected && trace->status==ShockPressureStatus::fatal && std::string(trace->error.data()).find("internal failed probe")!=std::string::npos,"strict internal unbracketed must reject");
  unsigned hole_index=0;
  testing::set_shock_pressure_request_hook([&](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan){++hole_index;if(hole_index==1 || hole_index==3){request.minimum_K=200;request.maximum_K=201;}}});
  rejected=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const std::runtime_error& ex){rejected=std::string(ex.what())=="Automatic shock scan has an internal failed probe";}
  check(rejected && trace->probes[0].status==ShockPressureStatus::unbracketed && trace->probes[1].status==ShockPressureStatus::ok && trace->probes[2].status==ShockPressureStatus::unbracketed,"interior unbracketed after successful probe was skipped");
  // All classifications come from real validated temperature probes.
  testing::set_shock_pressure_request_hook([](ShockPressureStage stage,ShockRequest& request){if(stage==ShockPressureStage::scan){request.minimum_K=200;request.maximum_K=201;}});
  bool all_sampled=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const ShockAllSampledEnergyUnbracketed& ex){all_sampled=std::string(ex.what())=="All 33 sampled shock pressures have unbracketed energy roots; between samples is unsearched";}
  check(all_sampled && trace->count==33,"all-sampled typed outcome missing");
  unsigned last_scan=0;
  testing::set_shock_pressure_hook([&](ShockPressureStage stage,double){if(stage==ShockPressureStage::scan && ++last_scan==33)throw CalculationCancelled(CalculationCancelled::Reason::deadline);});
  bool expired33=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const CalculationCancelled& ex){expired33=ex.reason()==CalculationCancelled::Reason::deadline;}
  check(expired33 && trace->status==ShockPressureStatus::deadline && trace->count==33,"deadline at final sample was swallowed");
  last_scan=0;
  testing::set_shock_pressure_hook([&](ShockPressureStage stage,double){if(stage==ShockPressureStage::scan && ++last_scan==33)throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
  bool cancelled33=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const CalculationCancelled& ex){cancelled33=ex.reason()==CalculationCancelled::Reason::cancelled;}
  check(cancelled33 && trace->status==ShockPressureStatus::cancelled && trace->count==33,"cancellation at final sample was swallowed");
  testing::set_shock_pressure_hook({});
  const auto clock_start=CalculationBudget::Clock::now();std::size_t ticks=0;
  CalculationBudget counting(clock_start+std::chrono::hours(1),[&]{++ticks;return clock_start;});
  auto timed=q;timed.budget=&counting;
  try{(void)solve_shock_velocity_auto_strict(timed,du,d,*trace);}catch(const ShockAllSampledEnergyUnbracketed&){}
  const auto final_tick=ticks;ticks=0;
  CalculationBudget expire_after(clock_start+std::chrono::hours(1),[&]{return ++ticks>=final_tick?clock_start+std::chrono::hours(2):clock_start;});
  timed.budget=&expire_after;bool expired_after=false;
  try{(void)solve_shock_velocity_auto_strict(timed,du,d,*trace);}catch(const CalculationCancelled& ex){expired_after=ex.reason()==CalculationCancelled::Reason::deadline;}
  check(expired_after && trace->status==ShockPressureStatus::deadline && trace->count==33,"deadline after final sample was swallowed");
  ticks=0;auto token=std::make_shared<CancellationState>();
  CalculationBudget cancel_after(clock_start+std::chrono::hours(1),[&]{if(++ticks+1>=final_tick)token->cancel();return clock_start;},token);
  timed.budget=&cancel_after;bool cancelled_after=false;
  try{(void)solve_shock_velocity_auto_strict(timed,du,d,*trace);}catch(const CalculationCancelled& ex){cancelled_after=ex.reason()==CalculationCancelled::Reason::cancelled;}
  check(cancelled_after && trace->status==ShockPressureStatus::cancelled && trace->count==33,"cancellation after final sample was swallowed");
  testing::set_shock_pressure_request_hook({});
  {
   // With a 420 K lower bound the analytic gas has seven valid high-pressure
   // samples. Their velocity jumps all exceed that of the 400 K solution.
   auto upper=q;upper.minimum_K=420;upper.budget=&counting;ticks=0;
   std::string message;
   try{(void)solve_shock_velocity_auto_strict(upper,du,d,*trace);}
   catch(const ShockSampledVelocityUnbracketed& ex){message=ex.what();}
   check(!message.empty() && message==trace->error.data() && trace->status==ShockPressureStatus::velocity_unbracketed &&
         !trace->interrupted && trace->count==33 && !trace->dropped,"typed velocity miss or trace missing");
   for(std::size_t k=0;k<trace->count;++k){
    check(trace->probes[k].stage==ShockPressureStage::scan &&
          trace->probes[k].status==(k<26 ? ShockPressureStatus::unbracketed : ShockPressureStatus::ok),
          "velocity miss misclassified an energy probe");
   }
   const auto classify_tick=ticks;ticks=0;
   auto stop_token=std::make_shared<CancellationState>();
   CalculationBudget cancel_velocity(clock_start+std::chrono::hours(1),[&]{
    if(++ticks>=classify_tick)stop_token->cancel();
    return clock_start;
   },stop_token);
   upper.budget=&cancel_velocity;bool stopped=false;
   try{(void)solve_shock_velocity_auto_strict(upper,du,d,*trace);}
   catch(const CalculationCancelled& ex){stopped=ex.reason()==CalculationCancelled::Reason::cancelled;}
   check(stopped && trace->interrupted && trace->status==ShockPressureStatus::cancelled &&
         trace->count==33 && trace->probes[32].status==ShockPressureStatus::ok,
         "cancellation after the final valid pressure probe was swallowed");

   upper.budget=nullptr;
   for(bool request_hook:{false,true}){
    unsigned samples=0;
    auto spoof=[&](ShockPressureStage stage,auto&&){
     if(stage==ShockPressureStage::scan && ++samples==33)throw ShockSampledVelocityUnbracketed(message);
    };
    if(request_hook)testing::set_shock_pressure_request_hook(spoof);
    else testing::set_shock_pressure_hook(spoof);
    bool hook_failed=false;
    try{(void)solve_shock_velocity_auto_strict(upper,du,d,*trace);}
    catch(const ShockSampledVelocityUnbracketed&){throw std::runtime_error("hook impersonated a velocity miss");}
    catch(const std::runtime_error& ex){hook_failed=std::string(ex.what()).find("test hook failed")!=std::string::npos;}
    testing::set_shock_pressure_hook({});testing::set_shock_pressure_request_hook({});
    check(hook_failed && trace->status==ShockPressureStatus::fatal && trace->count==33 &&
          trace->probes[32].status==ShockPressureStatus::fatal,"spoofed velocity miss must be fatal");
   }
  }
  testing::set_shock_pressure_hook([](ShockPressureStage,double){throw ShockEnergyUnbracketed("spoofed");});
  rejected=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const ShockEnergyUnbracketed&){throw std::runtime_error("hook exception escaped as physical failure");}catch(const std::runtime_error& ex){rejected=std::string(ex.what()).find("test hook failed")!=std::string::npos;}
  check(rejected && trace->status==ShockPressureStatus::fatal && trace->probes[0].status==ShockPressureStatus::fatal,"hook failure cannot impersonate a physical result");
  testing::set_shock_pressure_hook({});
  testing::set_shock_pressure_hook([](ShockPressureStage,double){throw ShockAllSampledEnergyUnbracketed("spoofed aggregate");});
  rejected=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const ShockAllSampledEnergyUnbracketed&){throw std::runtime_error("hook impersonated all-sampled outcome");}catch(const std::runtime_error& ex){rejected=std::string(ex.what()).find("test hook failed")!=std::string::npos;}
  check(rejected && trace->status==ShockPressureStatus::fatal,"hook aggregate failure must be fatal");
  testing::set_shock_pressure_hook({});
  for(auto stage:{ShockPressureStage::endpoint,ShockPressureStage::refinement}){
   testing::set_shock_pressure_request_hook([&](ShockPressureStage s,ShockRequest& request){if(s==stage)request.minimum_K=590;});
   bool real_failure=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const ShockEnergyUnbracketed& ex){real_failure=std::string(ex.what())=="Shock energy root is not bracketed";}
   check(real_failure && trace->status==ShockPressureStatus::fatal && trace->probes[trace->count-1].stage==stage && trace->probes[trace->count-1].status==ShockPressureStatus::fatal,"physical unbracketed outside scan must fail");
  }
  testing::set_shock_pressure_request_hook({});
  for(auto stage:{ShockPressureStage::scan,ShockPressureStage::endpoint,ShockPressureStage::refinement}){
   testing::set_shock_pressure_hook([&](ShockPressureStage s,double){if(s==stage)throw std::runtime_error("forced structural");});
   rejected=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const std::runtime_error& ex){rejected=std::string(ex.what())=="forced structural";}
   check(rejected && trace->count && trace->status==ShockPressureStatus::fatal && trace->probes[trace->count-1].status==ShockPressureStatus::fatal && std::string(trace->error.data())=="forced structural","strict structural failure");
   testing::set_shock_pressure_hook([&](ShockPressureStage s,double){if(s==stage)throw 7;});
   bool unknown=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(int value){unknown=value==7;}
   check(unknown && trace->status==ShockPressureStatus::fatal && trace->probes[trace->count-1].status==ShockPressureStatus::fatal && std::string(trace->error.data())=="Non-standard exception","strict unknown failure");
   testing::set_shock_pressure_hook([&](ShockPressureStage s,double){if(s==stage)throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
   bool stopped=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const CalculationCancelled& ex){stopped=ex.reason()==CalculationCancelled::Reason::cancelled;}
   check(stopped && trace->interrupted && trace->status==ShockPressureStatus::cancelled && trace->probes[trace->count-1].status==ShockPressureStatus::cancelled,"strict cancellation");
   testing::set_shock_pressure_hook([&](ShockPressureStage s,double){if(s==stage)throw CalculationCancelled(CalculationCancelled::Reason::deadline);});
   bool expired=false;try{(void)solve_shock_velocity_auto_strict(q,du,d,*trace);}catch(const CalculationCancelled& ex){expired=ex.reason()==CalculationCancelled::Reason::deadline;}
   check(expired && trace->interrupted && trace->status==ShockPressureStatus::deadline && trace->probes[trace->count-1].status==ShockPressureStatus::deadline,"strict deadline");
  }

 }
 auto bad=r;bad.minimum_pressure_Pa=p;reject([&]{solve_shock_velocity(bad,d);});bad=r;bad.particle_velocity_jump_m_s=0;reject([&]{solve_shock_velocity(bad,d);});bad=r;bad.particle_velocity_jump_m_s=1e300;reject([&]{solve_shock_velocity(bad,d);});bad=r;bad.initial.candidates.push_back("H");reject([&]{solve_shock_velocity(bad,d);});
 CalculationBudget stop;stop.cancel();bad=r;bad.initial.budget=&stop;bool cancelled=false;try{solve_shock_velocity(bad,d);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 q.budget=&stop;cancelled=false;try{solve_shock_velocity_auto(q,du,d);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"automatic cancellation");q.budget=nullptr;
 auto ion=h;ion.name="H+";ion.charge=1;Species electron{"e-",{},false,{i},false,0,"analytic",-1};auto plasma=std::vector<Species>{h,ion,electron};
 auto tp=solve(Request{400,200000,e,{"H","H+","e-"},true},plasma);const double vi=tp.properties.ideal_gas_volume_m3*1.5;
 const double hi=tp.properties.enthalpy_J-200000*tp.properties.ideal_gas_volume_m3-.5*(p+200000)*(vi-tp.properties.ideal_gas_volume_m3)+p*vi;
 ShockRequest ion_start{p,hi,vi,0,300,600,e,{"H","H+","e-"},true};
 ShockVelocityRequest charged{ion_start,std::sqrt((200000-p)*(vi-tp.properties.ideal_gas_volume_m3)),150000,250000};auto charged_result=solve_shock_velocity(charged,plasma);
 double pos=0,neg=0;for(const auto& item:charged_result.state.tp_result.amounts){if(item.charge>0)pos+=item.moles*item.charge;else neg-=item.moles*item.charge;}
 check(pos>0 && neg>0 && std::abs(pos-neg)<1e-9*std::max(pos,neg),"ion charge");
 const auto auto_ion=solve_shock_velocity_auto(ion_start,charged.particle_velocity_jump_m_s,plasma);
 check(std::abs(auto_ion.state.tp_result.pressure_Pa/200000-1)<1e-6,"automatic ion pressure");
 // Independent bound check: fractional atom count raises the heavy-particle
 // limit and a doubly charged ion allows two electrons per heavy particle.
 auto half=h;half.name="Hhalf";half.atoms[1]=.5;
 auto doubly=h;doubly.name="H++";doubly.charge=2;
 auto negative=h;negative.name="H-";negative.charge=-1;
 std::vector<Species> fractional{h,half,doubly,negative,electron};
 const std::vector<std::string> fractional_names{"H","Hhalf","H++","H-","e-"};
 auto fractional_tp=solve(Request{400,200000,e,fractional_names,true},fractional);
 const double fractional_v=fractional_tp.properties.ideal_gas_volume_m3*1.5;
 const double fractional_h=fractional_tp.properties.enthalpy_J-200000*fractional_tp.properties.ideal_gas_volume_m3-.5*(p+200000)*(fractional_v-fractional_tp.properties.ideal_gas_volume_m3)+p*fractional_v;
 ShockRequest fractional_start{p,fractional_h,fractional_v,0,300,600,e,fractional_names,true};
 const double fractional_jump=std::sqrt((200000-p)*(fractional_v-fractional_tp.properties.ideal_gas_volume_m3));
 const auto fractional_result=solve_shock_velocity_auto(fractional_start,fractional_jump,fractional);
 check(std::abs(fractional_result.state.tp_result.pressure_Pa/200000-1)<1e-6,"fractional ion pressure");
 double plus=0,minus=0,negative_heavy=0;
 for(const auto& item:fractional_result.state.tp_result.amounts){if(item.charge>0)plus+=item.moles*item.charge;else minus-=item.moles*item.charge;if(item.name=="H-")negative_heavy=item.moles;}
 check(negative_heavy>0 && plus>0 && minus>0 && std::abs(plus-minus)<1e-9*std::max(plus,minus),"fractional heavy-ion charge");
 const double max_moles=6*mol, qb=max_moles*gas_constant*600/fractional_v, db=fractional_jump*fractional_jump/fractional_v;
 const double upper_bound=(p+qb+db+std::sqrt((p-qb)*(p-qb)+2*db*(p+qb)+db*db))/2;
 check(fractional_result.scanned_pressure_range_Pa && (*fractional_result.scanned_pressure_range_Pa)[1]>=upper_bound,"fractional ion conservative bound");
 for(int charge:{0,1,-1}) {
  auto atomless=electron;atomless.name="atomless";atomless.charge=charge;
  auto invalid_data=fractional;invalid_data.push_back(atomless);
  auto invalid=fractional_start;invalid.candidates.push_back("atomless");
  bool specific=false;try{(void)solve_shock_velocity_auto(invalid,fractional_jump,invalid_data);}catch(const std::runtime_error& ex){specific=std::string(ex.what()).find("Invalid atomless shock species")!=std::string::npos;}
  check(specific,"invalid atomless species did not trigger specific rejection");
 }
 bad=r;bad.particle_velocity_jump_m_s=1e-6;bad.minimum_pressure_Pa=p*(1+1e-10);bad.maximum_pressure_Pa=p*(1+2e-10);reject([&]{solve_shock_velocity(bad,d);});
 // Negative Cv is permitted by generic NASA9 data and creates two distinct
 // compression roots: an enclosing interval cannot silently select one.
 i.coefficients[2]=.3;i.minimum_K=50;i.maximum_K=3000;h.intervals={i};d={h};const double vref=mol*gas_constant*2000/p,E=p*vref;
 ShockRequest two{p,-.05*E,vref,0,50,3000,e,{"H"},false};ShockVelocityRequest ambiguous{two,std::sqrt(.14949494949494951*E),115000,140000};
 two.final_pressure_Pa=115000;const auto left=solve_shock_ps(two,d);
 two.final_pressure_Pa=140000;const auto right=solve_shock_ps(two,d);
 check(left.particle_velocity_jump_m_s<ambiguous.particle_velocity_jump_m_s && right.particle_velocity_jump_m_s<ambiguous.particle_velocity_jump_m_s,"double-root endpoints");
 two.final_pressure_Pa=125000;const auto middle=solve_shock_ps(two,d);
 check(middle.particle_velocity_jump_m_s>ambiguous.particle_velocity_jump_m_s,"double-root intermediate state");
 bool not_bracketed=false;try{(void)solve_shock_velocity(ambiguous,d);}catch(const std::runtime_error& ex){not_bracketed=std::string(ex.what()).find("not bracketed")!=std::string::npos;}
 check(not_bracketed,"double-root interval was not rejected by branch check");
 std::cout<<"shock velocity checks passed\n";return 0;
 }catch(const std::exception&ex){std::cerr<<ex.what()<<"\n";return 1;}}
