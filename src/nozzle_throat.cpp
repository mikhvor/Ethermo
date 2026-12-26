#include "nozzle_throat.hpp"
#include "ideal_equilibrium.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
namespace ethermo {
struct SoundPhaseChange final : std::runtime_error { using std::runtime_error::runtime_error; };
static std::set<std::string> active_condensates(const NozzleResult& v) {
 std::set<std::string> active;
 for(const auto& item:v.exit.tp_result.amounts)
  if(item.condensed && item.moles>0)active.insert(item.name);
 return active;
}
double detail::verify_throat_sound(const NozzleResult& center,double basis_kg,double step,
        const std::function<NozzleResult(double)>& probe) {
 const double v=center.exit.tp_result.properties.ideal_gas_volume_m3/basis_kg;
 auto derivative=[&](double delta){
  auto l=probe(-delta),r=probe(delta);
  if(active_condensates(l)!=active_condensates(center) || active_condensates(r)!=active_condensates(center))
   throw SoundPhaseChange("Throat sound derivative crosses a phase transition");
  const double vl=l.exit.tp_result.properties.ideal_gas_volume_m3/basis_kg,vr=r.exit.tp_result.properties.ideal_gas_volume_m3/basis_kg;
  const double dp=r.exit.tp_result.pressure_Pa-l.exit.tp_result.pressure_Pa,dv=vr-vl;
  if(!std::isfinite(dv)||!(dv<0)||std::abs(dv)<=1e-8*v || !std::isfinite(dp)||dp<=0)throw std::runtime_error("Throat sound derivative is not resolved");
  const double a2=-v*v*dp/dv;if(!std::isfinite(a2)||a2<=0)throw std::runtime_error("Invalid throat sound derivative");
  return std::array<double,3>{std::sqrt(a2),l.mass_flux_kg_m2_s,r.mass_flux_kg_m2_s};
 };
 const auto coarse=derivative(step),fine=derivative(step/2);
 if(std::abs(coarse[0]/fine[0]-1)>2e-3 || std::abs(center.velocity_m_s/fine[0]-1)>2e-3 ||
    !(center.mass_flux_kg_m2_s>fine[1] && center.mass_flux_kg_m2_s>fine[2]))
  throw std::runtime_error("Throat maximum or sound speed is numerically indeterminate");
 return fine[0];
}
namespace {
using PressureProbe=std::function<NozzleResult(double)>;
// The maximum can coincide with the onset of a new condensate. In
// that case the two limits of dV/dP must be checked independently.
std::optional<NozzleThroatResult> condensation_peak(const NozzleRequest& input,
        const PressureProbe& evaluate,double lo,double hi,double sampled_flux) {
 const double p0=input.chamber.pressure_Pa;
 auto low=evaluate(lo),high=evaluate(hi);
 const auto liquid=active_condensates(low);
 if(liquid.size()!=1 || !active_condensates(high).empty())return {};
 const double initial_lo=lo,initial_hi=hi;
 for(int i=0;i<32 && hi-lo>1e-6;++i) {
  // A probe exactly at saturation can have indeterminate phase
  // stability. Only fully verified states may move either endpoint.
  bool progress=false;
  for(double fraction:{.5,.25,.75,.125,.875}) {
   const double mid=lo+(hi-lo)*fraction;
   NozzleResult point;
   try {point=evaluate(mid);}
   catch(const MXPhaseIndeterminate&) {continue;}
   const auto phases=active_condensates(point);
   if(phases==liquid){lo=mid;low=std::move(point);}
   else if(phases.empty()){hi=mid;high=std::move(point);}
   else return {};
   progress=true;break;
  }
  if(!progress)break;
 }
 // Check that the limits coincide in state and composition. Never label
 // a discontinuity in enthalpy, phase amount or mass flux as a maximum.
 const auto& left=low.exit.tp_result;
 const auto& right=high.exit.tp_result;
 const auto near=[](double a,double b) {
  return std::abs(a-b)<=1e-5*std::max({1.,std::abs(a),std::abs(b)});
 };
 if(hi-lo>7e-6 || left.amounts.size()!=right.amounts.size() || !near(left.temperature_K,right.temperature_K) ||
    !near(left.properties.enthalpy_J,right.properties.enthalpy_J) ||
    !near(left.properties.ideal_gas_volume_m3,right.properties.ideal_gas_volume_m3) ||
    !near(low.mass_flux_kg_m2_s,high.mass_flux_kg_m2_s) ||
    high.mass_flux_kg_m2_s<sampled_flux)return {};
 double total=0;
 for(const auto& item:right.amounts)total+=item.moles;
 for(const auto& item:left.amounts) {
  const auto it=std::find_if(right.amounts.begin(),right.amounts.end(),
                             [&](const auto& a){return a.name==item.name;});
  if(it==right.amounts.end() || std::abs(item.moles-it->moles)>1e-5*total)return {};
 }
 const auto limit=[&](const NozzleResult& edge,double x,double step)->std::optional<double> {
  const double v=edge.exit.tp_result.properties.ideal_gas_volume_m3/input.basis_kg;
  const double p=edge.exit.tp_result.pressure_Pa;
  const auto sample=[&](double d) {
   const auto state=evaluate(x+d);
   if(active_condensates(state)!=active_condensates(edge) ||
      !(state.mass_flux_kg_m2_s<edge.mass_flux_kg_m2_s && state.mass_flux_kg_m2_s<high.mass_flux_kg_m2_s))
    return 0.;
   return state.exit.tp_result.properties.ideal_gas_volume_m3/input.basis_kg;
  };
  const double a=sample(step/2),b=sample(step),c=sample(step*2);
  if(!(a>0 && b>0 && c>0))return {};
  // Three-point one-sided dV/dln(P) at two resolutions.
  const double coarse=(4*b-3*v-c)/(2*step),fine=(4*a-3*v-b)/step;
  if(!(coarse<0 && fine<0) || std::abs(coarse/fine-1)>2e-4)return {};
  const double speed=std::sqrt(-v*v*p/fine);
  const double other=std::sqrt(-v*v*p/coarse);
  if(!std::isfinite(other) || !(step<0 ? std::max(speed,other)<std::min(low.velocity_m_s,high.velocity_m_s)
                                       : std::min(speed,other)>std::max(low.velocity_m_s,high.velocity_m_s)))return {};
  if(!std::isfinite(speed) || speed<=0)return {};
  return speed;
 };
 if(lo-.002<=initial_lo || hi+.002>=initial_hi)return {};
 const auto lower=limit(low,lo,-.001),upper=limit(high,hi,.001);
 if(!lower || !upper)return {};
 // Report the verified gas-side limit. No single sonic speed
 // represents this maximum at a change in the active phases.
 return NozzleThroatResult{std::move(high),std::nullopt,{p0*std::exp(lo),p0*std::exp(hi)},
                            {},ThroatSoundLimits{*lower,*upper}};
}
NozzleThroatResult calculate(const NozzleRequest& original,const PressureProbe& callback,
                             ThroatTrace* trace=nullptr,const PressureProbe& edge_probe={},bool condensation=false) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(original.budget && original.chamber.budget && original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting throat budgets");
 const auto* budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);
 budget->checkpoint();
 if(!std::isfinite(original.chamber.pressure_Pa)||original.chamber.pressure_Pa<=0)throw std::runtime_error("Invalid throat chamber pressure");
 const double p0=original.chamber.pressure_Pa;
 if(!callback)throw std::runtime_error("Missing throat evaluator");
 bool at_edge=false;
 auto evaluate=[&](double x,ThroatProbeStage stage){
  const double pressure=p0*std::exp(x);
  ThroatProbe* entry=nullptr;
  if(trace){
   if(trace->count<trace->probes.size()){
    entry=&trace->probes[trace->count++];*entry=ThroatProbe{};
    entry->pressure_Pa=pressure;entry->stage=stage;
   }else ++trace->dropped;
  }
  auto save=[&](const char* text) noexcept {
   if(!entry || !text)return;
   std::size_t i=0;
   for(;i+1<entry->error.size() && text[i];++i){
    const unsigned char c=static_cast<unsigned char>(text[i]);
    entry->error[i]=(c>=32 && c<127)?static_cast<char>(c):'?';
   }
   entry->error[i]='\0';entry->error_truncated=text[i]!='\0';
  };
  auto stopped=[&](const CalculationCancelled& e) noexcept {
   if(entry)entry->status=e.reason()==CalculationCancelled::Reason::deadline?ThroatProbeStatus::deadline:ThroatProbeStatus::cancelled;
  };
  try{
   budget->checkpoint();auto r=(at_edge && edge_probe ? edge_probe : callback)(pressure);budget->checkpoint();
   if(entry)entry->status=ThroatProbeStatus::ok;
   return r;
  }catch(const CalculationCancelled& e){
   stopped(e);
   throw;
  }catch(const std::exception& e){
   if(!trace)throw;
   save(e.what());
   try{budget->checkpoint();}catch(const CalculationCancelled& e){stopped(e);throw;}
   if(entry)entry->status=dynamic_cast<const ThroatRecoverableError*>(&e)?ThroatProbeStatus::recoverable:ThroatProbeStatus::fatal;
   throw;
  }catch(...){
   if(!trace)throw;
   save("Non-standard exception");
   try{budget->checkpoint();}catch(const CalculationCancelled& e){stopped(e);throw;}
   if(entry)entry->status=ThroatProbeStatus::fatal;
   throw;
  }
 };
 struct Trial{double x;std::optional<NozzleResult> state;};
 std::vector<Trial> points;
 // Finite scan is evidence of a local maximum only. Failed points split the
 // domain; they are never interpreted as the physical boundary.
 constexpr int n=24;const double lower=std::log(.01),upper=std::log(.98);
 bool only_temperature_failures=true;
 for(int i=0;i<=n;++i){
  const double x=lower+(upper-lower)*i/n;
  try{points.push_back({x,evaluate(x,ThroatProbeStage::scan)});}
  catch(const CalculationCancelled&){throw;}
  catch(const NozzleTemperatureAmbiguity&){throw;}
  catch(const PSEntropyBelowRange&){
   if(trace)throw;
   points.push_back({x,std::nullopt});
  }
  catch(const ThroatRecoverableError&){
   only_temperature_failures=false;
   points.push_back({x,std::nullopt});
  }
  catch(const std::runtime_error&){
   if(trace)throw;
   only_temperature_failures=false;
   points.push_back({x,std::nullopt});
  }
 }
 budget->checkpoint();
 auto first=std::find_if(points.begin(),points.end(),[](const Trial& p){return bool(p.state);});
 auto last=std::find_if(points.rbegin(),points.rend(),[](const Trial& p){return bool(p.state);});
 if(first==points.end()){
  if(only_temperature_failures)throw NozzleThroatTemperatureLimit("Throat scan has no successful probes above the lower temperature bound");
  throw NozzleThroatScanMiss("Throat scan has no successful probes");
 }
 for(auto it=first;it!=last.base();++it)if(!it->state)throw std::runtime_error("Throat scan has an internal failed probe");
 std::vector<size_t> maxima;
 for(size_t i=1;i+1<points.size();++i)if(points[i-1].state&&points[i].state&&points[i+1].state){
  const double a=points[i-1].state->mass_flux_kg_m2_s,b=points[i].state->mass_flux_kg_m2_s,c=points[i+1].state->mass_flux_kg_m2_s;
  if(b>a && b>c)maxima.push_back(i);
 }
 // A cold prefix can hide the lower-pressure neighbor of the maximum.
 // Do not retry across a gap, a second peak or a failure at high pressure.
 double lo=0,hi=0;
 if(maxima.size()==1) {
  const auto k=maxima.front();
  lo=points[k-1].x;hi=points[k+1].x;
  if(condensation) {
   const auto at=[&](double x){return evaluate(x,ThroatProbeStage::refine);};
   if(auto peak=condensation_peak(original,at,lo,hi,points[k].state->mass_flux_kg_m2_s))
    return std::move(*peak);
  }
 } else if(maxima.empty() && only_temperature_failures && first!=points.begin() && last.base()==points.end()){
  for(auto it=first+1;it!=points.end();++it)
   if(!(it->state->mass_flux_kg_m2_s<(it-1)->state->mass_flux_kg_m2_s))
    throw std::runtime_error("Throat scan does not identify one interior local maximum");
  bool peak=false;
  if(original.refine_temperature_edge && !trace && first+1!=points.end()){
   // Subdivide only the last cold pressure interval. Require a rise
   // and a fall in the successful samples, with room for both sound
   // speed probes in the verified bracket. Never use a failed endpoint.
   at_edge=true;
   hi=(first+1)->x;
   double previous=first->state->mass_flux_kg_m2_s;
   if(edge_probe) {
    // Compare the endpoint and the new probes at the same precision.
    previous=evaluate(first->x,ThroatProbeStage::scan).mass_flux_kg_m2_s;
    if(!(previous>evaluate(hi,ThroatProbeStage::scan).mass_flux_kg_m2_s))
     throw std::runtime_error("Throat edge is ambiguous at tighter entropy tolerance");
   }
   double cold=(first-1)->x;
   lo=first->x;
   const double step=(lo-cold)/n;
   // Bisect the remaining gap near the temperature floor so the
   // derivative at x-0.01 can still lie inside the successful samples.
   for(int i=0;i<n+6 && lo-cold>1e-4;++i){
    const double trial=lo-std::min(step,(lo-cold)/2);
    double flux;
    try{flux=evaluate(trial,ThroatProbeStage::scan).mass_flux_kg_m2_s;}
    catch(const PSEntropyBelowRange&){budget->checkpoint();cold=trial;continue;}
    if(!(flux>0) || !std::isfinite(flux) || flux==previous || (peak && flux>previous))
     throw std::runtime_error("Throat edge does not identify one interior local maximum");
    if(flux<previous)peak=true;
    previous=flux;
    lo=trial;
   }
  }
  if(!peak)throw NozzleThroatTemperatureLimit("Throat scan does not bracket the maximum above the lower temperature bound");
 } else if(maxima.empty() && first!=points.begin() && last.base()==points.end()) {
  throw NozzleThroatScanMiss("Throat scan does not identify one interior local maximum");
 } else throw std::runtime_error("Throat scan does not identify one interior local maximum");
 const double initial_lo=lo,initial_hi=hi;
 constexpr double phi=.6180339887498948482;
 double x1=hi-phi*(hi-lo),x2=lo+phi*(hi-lo);auto a=evaluate(x1,ThroatProbeStage::refine),b=evaluate(x2,ThroatProbeStage::refine);
 for(unsigned i=0;i<20;++i){budget->checkpoint();if(a.mass_flux_kg_m2_s<b.mass_flux_kg_m2_s){lo=x1;x1=x2;a=std::move(b);x2=lo+phi*(hi-lo);b=evaluate(x2,ThroatProbeStage::refine);}else{hi=x2;x2=x1;b=std::move(a);x1=hi-phi*(hi-lo);a=evaluate(x1,ThroatProbeStage::refine);}}
 const double x=(lo+hi)/2;auto center=evaluate(x,ThroatProbeStage::center);
 if(!(x-.01>initial_lo && x+.01<initial_hi))throw std::runtime_error("Throat derivative probes exceed the verified local bracket");
 double sound=0,step=.01;
 for(;;step/=2) {
  try {
   sound=detail::verify_throat_sound(center,original.basis_kg,step,[&](double offset) {
    return evaluate(x+offset,ThroatProbeStage::derivative);
   });
   break;
  } catch(const SoundPhaseChange&) {
   if(!condensation || step<1e-8)throw;
   budget->checkpoint();
  }
 }
 NozzleThroatResult out{std::move(center),sound,{p0*std::exp(initial_lo),p0*std::exp(initial_hi)},
  {"Observed local gas-flow maximum only. Scan covers 0.01–0.98 of chamber pressure; failed probes split the scan and are not physical boundaries. Stability, existence and uniqueness between probes and outside the reported local bracket are not established."}};
 if(condensation) {
  out.warnings.clear();
  if(step<.01)out.warnings.push_back("Шаг проверки скорости звука уменьшен для сохранения фаз. Обе оценки согласуются.");
 }
 for(auto& warning:out.state.warnings) {
  const std::string text="throat, condensed volume and freezing are not modeled";
  const auto pos=warning.find(text);
  if(pos!=std::string::npos)warning.replace(pos,text.size(),"condensed volume and freezing are not modeled");
 }
 return out;
}
}
NozzleThroatResult solve_nozzle_throat_strict(const NozzleRequest& request,const std::function<NozzleResult(double)>& evaluator,ThroatTrace& trace,bool condensation) {
 trace.reset();
 try{return calculate(request,evaluator,&trace,{},condensation);}
 catch(const CalculationCancelled& e){trace.interrupted=true;trace.interruption_reason=e.reason();throw;}
}
NozzleThroatResult solve_nozzle_throat_with_evaluator(const NozzleRequest& request,const std::function<NozzleResult(double)>& evaluator,bool condensation) {
 return calculate(request,evaluator,nullptr,{},condensation);
}
NozzleThroatResult solve_nozzle_throat(const NozzleRequest& original,const std::vector<Species>& data) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(original.budget && original.chamber.budget && original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting throat budgets");
 auto request=original;request.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);request.chamber.budget=request.budget;
 const auto probe=[&](double pressure){request.exit_pressure_Pa=pressure;return solve_nozzle(request,data);};
 return calculate(request,probe,nullptr,[&](double pressure){
  auto edge=request;edge.refine_entropy=true;edge.exit_pressure_Pa=pressure;
  return solve_nozzle(edge,data);
 });
}
}
