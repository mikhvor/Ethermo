#include "shock_velocity.hpp"
#include "flow_fixed.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
namespace ethermo {
#ifdef ETHERMO_SHOCK_VELOCITY_TESTING
namespace testing {
thread_local std::function<void(ShockPressureStage,double)> shock_pressure_hook;
thread_local std::function<void(ShockPressureStage,ShockRequest&)> shock_pressure_request_hook;
void set_shock_pressure_hook(std::function<void(ShockPressureStage,double)> hook){shock_pressure_hook=std::move(hook);}
void set_shock_pressure_request_hook(std::function<void(ShockPressureStage,ShockRequest&)> hook){shock_pressure_request_hook=std::move(hook);}
}
#endif
namespace {
ShockResult pressure_probe(const ShockRequest& input,double pressure,const std::vector<Species>& data,
                           const CalculationBudget* budget,ShockPressureTrace* trace,ShockPressureStage stage) {
 ShockPressureProbe* entry=nullptr;
 if(trace){if(trace->count<trace->probes.size()){entry=&trace->probes[trace->count++];*entry=ShockPressureProbe{};entry->pressure_Pa=pressure;entry->stage=stage;}else ++trace->dropped;}
 auto save=[&](const char* text) noexcept {if(!entry||!text)return;size_t i=0;for(;i+1<entry->error.size()&&text[i];++i){unsigned char c=static_cast<unsigned char>(text[i]);entry->error[i]=(c>=32&&c<127)?static_cast<char>(c):'?';}entry->error[i]='\0';entry->error_truncated=text[i]!='\0';};
 auto stopped=[&](const CalculationCancelled& e) noexcept {if(entry)entry->status=e.reason()==CalculationCancelled::Reason::deadline?ShockPressureStatus::deadline:ShockPressureStatus::cancelled;};
 try{
  budget->checkpoint();auto q=input;q.final_pressure_Pa=pressure;q.budget=budget;
  #ifdef ETHERMO_SHOCK_VELOCITY_TESTING
  if(trace){try{
   if(testing::shock_pressure_hook)testing::shock_pressure_hook(stage,pressure);
   if(testing::shock_pressure_request_hook)testing::shock_pressure_request_hook(stage,q);
  }catch(const ShockEnergyUnbracketed& e){throw std::runtime_error(std::string("Shock pressure test hook failed: ")+e.what());}
   catch(const ShockExpansion& e){throw std::runtime_error(std::string("Shock pressure test hook failed: ")+e.what());}
   catch(const ShockSampledVelocityUnbracketed& e){throw std::runtime_error(std::string("Shock pressure test hook failed: ")+e.what());}
   catch(const ShockAllSampledEnergyUnbracketed& e){throw std::runtime_error(std::string("Shock pressure test hook failed: ")+e.what());}}
  #endif
  auto result=solve_shock_ps(q,data);budget->checkpoint();
  if(trace&&(!std::isfinite(result.particle_velocity_jump_m_s)||result.particle_velocity_jump_m_s<=0))throw std::runtime_error("Invalid computed velocity jump");
  if(entry)entry->status=ShockPressureStatus::ok;return result;
 }catch(const CalculationCancelled& e){stopped(e);throw;}
 catch(const std::exception& e){if(!trace)throw;save(e.what());try{budget->checkpoint();}catch(const CalculationCancelled& x){stopped(x);throw;}
  if(entry) {
   entry->status=ShockPressureStatus::fatal;
   if(stage==ShockPressureStage::scan) {
    if(dynamic_cast<const ShockEnergyUnbracketed*>(&e))entry->status=ShockPressureStatus::unbracketed;
    if(input.allow_expansion_edges && dynamic_cast<const ShockExpansion*>(&e))entry->status=ShockPressureStatus::expansion;
   }
  }
  throw;}
 catch(...){if(!trace)throw;save("Non-standard exception");try{budget->checkpoint();}catch(const CalculationCancelled& x){stopped(x);throw;}if(entry)entry->status=ShockPressureStatus::fatal;throw;}
}
constexpr unsigned pressure_iterations=128;
ShockVelocityResult calculate_manual(const ShockVelocityRequest& r,const std::vector<Species>& data,ShockPressureTrace* trace,
                                     unsigned remaining=pressure_iterations) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 const auto* budget=r.initial.budget?r.initial.budget:&local;budget->checkpoint();
 const auto u=r.particle_velocity_jump_m_s,p1=r.initial.initial_pressure_Pa,v1=r.initial.initial_volume_m3_kg;
 if(!std::isfinite(u)||u<=0||!std::isfinite(p1)||p1<=0||!std::isfinite(v1)||v1<=0||
    !std::isfinite(r.minimum_pressure_Pa)||!std::isfinite(r.maximum_pressure_Pa)||r.minimum_pressure_Pa<=p1||r.maximum_pressure_Pa<=r.minimum_pressure_Pa)
  throw std::runtime_error("Invalid velocity-jump shock pressure interval");
 const double u2=u*u;
 if(!std::isfinite(u2)||u2<=0||!std::isfinite(p1+u2/v1)||r.minimum_pressure_Pa<=p1+u2/v1)
  throw std::runtime_error("Pressure interval does not satisfy compression bound");
 auto evaluate=[&](double pressure,ShockPressureStage stage){auto v=pressure_probe(r.initial,pressure,data,budget,trace,stage);
  if(!std::isfinite(v.particle_velocity_jump_m_s)||v.particle_velocity_jump_m_s<=0)throw std::runtime_error("Invalid computed velocity jump");return v;};
 auto a=evaluate(r.minimum_pressure_Pa,ShockPressureStage::endpoint),b=evaluate(r.maximum_pressure_Pa,ShockPressureStage::endpoint);
 double lo=r.minimum_pressure_Pa,hi=r.maximum_pressure_Pa,fa=a.particle_velocity_jump_m_s-u,fb=b.particle_velocity_jump_m_s-u;
 if(!(fa<=0 && fb>=0) || a.particle_velocity_jump_m_s>=b.particle_velocity_jump_m_s)throw std::runtime_error("Velocity jump not bracketed by increasing compression states");
 constexpr double rel=1e-7;
 auto finish=[&](ShockResult x,unsigned steps){
  const double dv=v1-x.tp_result.properties.ideal_gas_volume_m3,dp=x.tp_result.pressure_Pa-p1;
  const double u1=r.initial.initial_enthalpy_J_kg-p1*v1;
  const double energy=x.internal_energy_J_kg-u1-(p1+x.tp_result.pressure_Pa)*dv/2;
  const double momentum=dp*dv-u2;
  const double escale=std::max({std::abs(x.internal_energy_J_kg),std::abs(u1),std::abs((p1+x.tp_result.pressure_Pa)*dv/2),1.});
  if(!(dv>0) || !std::isfinite(energy)||!std::isfinite(momentum)||std::abs(energy)>1e-8*escale||std::abs(momentum)>4*rel*u2)
   throw std::runtime_error("Velocity-jump shock conservation verification failed");
  ShockVelocityResult out;out.target_velocity_jump_m_s=u;out.velocity_residual_m_s=x.particle_velocity_jump_m_s-u;
  out.requested_pressure_bracket_Pa={r.minimum_pressure_Pa,r.maximum_pressure_Pa};out.final_pressure_bracket_Pa={lo,hi};out.iterations=steps;out.state=std::move(x);
  out.warnings.push_back("Material velocity jump is not the shock-front speed; ASTRA WS correspondence is unverified. The root was refined within the requested pressure bracket; other roots, continuity and global uniqueness are not established.");return out;};
 auto matches=[&](double f){return std::isfinite(f)&&std::abs(f)<=rel*u;};
 if(matches(fa)&&matches(fb))throw std::runtime_error("Ambiguous velocity-jump shock interval");
 if(matches(fa))return finish(std::move(a),0);if(matches(fb))return finish(std::move(b),0);
 for(unsigned i=1;i<=remaining;++i){budget->checkpoint();double mid=lo+(hi-lo)/2;if(mid==lo||mid==hi)throw std::runtime_error("Velocity-jump shock pressure bracket exhausted");
  auto x=evaluate(mid,ShockPressureStage::refinement);double f=x.particle_velocity_jump_m_s-u;
  if(!std::isfinite(f)||f<fa-rel*u||f>fb+rel*u)throw std::runtime_error("Non-monotonic sampled velocity-jump shock branch");
  if(matches(f))return finish(std::move(x),i);if(f<0){lo=mid;fa=f;}else{hi=mid;fb=f;}}
 throw std::runtime_error("Velocity-jump shock iteration limit");
}
ShockVelocityResult calculate_auto(const ShockRequest& input,double jump,const std::vector<Species>& data,ShockPressureTrace* trace) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(20));
 const auto* budget=input.budget?input.budget:&local;budget->checkpoint();
 if(!std::isfinite(jump)||jump<=0||!std::isfinite(input.initial_pressure_Pa)||input.initial_pressure_Pa<=0||
    !std::isfinite(input.initial_volume_m3_kg)||input.initial_volume_m3_kg<=0||
    !std::isfinite(input.maximum_K)||input.maximum_K<=0||(input.candidates.empty() && input.fixed_species.empty()))
  throw std::runtime_error("Invalid automatic shock input");
 double inventory=0;
 for(double b:input.element_moles){budget->checkpoint();if(!std::isfinite(b)||b<0)throw std::runtime_error("Invalid shock inventory");inventory+=b;}
 if(!std::isfinite(inventory)||inventory<=0)throw std::runtime_error("Shock inventory is unrepresentable");
 double minimum_atoms=std::numeric_limits<double>::infinity(),max_positive_charge=0;std::set<std::string> seen;
 for(const auto& name:detail::flow_products(input.candidates,input.fixed_species,data)){
  budget->checkpoint();if(!seen.insert(name).second)throw std::runtime_error("Duplicate shock candidate");
  const auto& s=find_species(data,name);
  if(s.condensed) {
   if(!input.allow_condensed)throw std::runtime_error("Shock requires a gas-only candidate set");
   if(s.charge)throw std::runtime_error("Charged condensates are unsupported in shock equilibrium");
   continue; // Only the gas sets the upper bound on pressure.
  }
  if(s.charge&&!input.ionized)throw std::runtime_error("Charged candidate requires ionization");
  double atoms=0;bool compatible=true;
  for(size_t e=0;e<element_count;++e){if(!std::isfinite(s.atoms[e])||s.atoms[e]<0)throw std::runtime_error("Invalid shock species atoms");atoms+=s.atoms[e];if(s.atoms[e]>0&&input.element_moles[e]==0)compatible=false;}
  if(!std::isfinite(atoms))throw std::runtime_error("Shock species atoms unrepresentable");
  if(atoms==0){if(name!="e-"||s.charge!=-1||!input.ionized)throw std::runtime_error("Invalid atomless shock species");continue;}
  if(name=="e-")throw std::runtime_error("Invalid electron record");
  if(compatible){minimum_atoms=std::min(minimum_atoms,atoms);max_positive_charge=std::max(max_positive_charge,static_cast<double>(s.charge));}
 }
 if(!std::isfinite(minimum_atoms)||minimum_atoms<=0)throw std::runtime_error("No compatible gas with atoms");
 // Inflate for accumulated floating-point error and the balance tolerance in
 // solve_shock_ps. Electron count cannot exceed total positive charge.
 const double nmax=(inventory/minimum_atoms)*(1+max_positive_charge)*(1+1e-8);
 const double q=(nmax*gas_constant*input.maximum_K)/input.initial_volume_m3_kg;
 // Use the same operation order as the pressure bracket check in
 // calculate_manual. A one-ULP difference can cancel nextafter below.
 const double d=(jump*jump)/input.initial_volume_m3_kg;
 const double p=input.initial_pressure_Pa,scale=std::max({p,q,d});
 if(!std::isfinite(nmax)||nmax<=0||!std::isfinite(q)||q<=0||!std::isfinite(d)||d<=0||!std::isfinite(scale)||scale<=0)
  throw std::runtime_error("Automatic shock pressure bound is unrepresentable");
 const double a=p/scale,b=q/scale,c=d/scale;
 const double discriminant=(a-b)*(a-b)+2*c*(a+b)+c*c;
 const double lower=p+d,upper=scale*((a+b+c)+std::sqrt(discriminant))*.5*(1+1e-8);
 if(!std::isfinite(lower)||lower<=p||!std::isfinite(upper)||upper<=lower)
  throw std::runtime_error("Automatic shock pressure interval is unrepresentable");
 const double first=std::nextafter(lower,std::numeric_limits<double>::infinity());
 if(!(first<upper))throw std::runtime_error("Automatic shock pressure interval exhausted");
 const double loglo=std::log(first),loghi=std::log(upper);
 using Sign=ShockEnergyUnbracketed::Sign;
 struct Trial{double pressure;std::optional<double> velocity;bool expansion;Sign energy;};
 std::vector<Trial> points;
 constexpr unsigned count=32;
 unsigned strict_unbracketed=0,expansions=0;
 auto sample=[&](double pressure)->Trial {
  try{return {pressure,pressure_probe(input,pressure,data,budget,trace,ShockPressureStage::scan).particle_velocity_jump_m_s,false,Sign::unknown};}
  catch(const CalculationCancelled&){throw;}
  catch(const ShockEnergyUnbracketed& e){if(trace)++strict_unbracketed;return {pressure,std::nullopt,false,e.sign};}
  catch(const ShockExpansion&){
   if(trace && !input.allow_expansion_edges)throw;
   ++expansions;
   return {pressure,std::nullopt,true,Sign::unknown};
  }
  catch(const std::runtime_error&){if(trace)throw;return {pressure,std::nullopt,false,Sign::unknown};}
 };
 for(unsigned i=0;i<=count;++i){
  budget->checkpoint();double pressure=std::exp(loglo+(loghi-loglo)*i/count);
  if(i==0)pressure=first;if(i==count)pressure=upper;
  points.push_back(sample(pressure));
 }
 unsigned remaining=pressure_iterations;
 const auto compressed=[](const Trial& t){return bool(t.velocity);};
 auto first_ok=points.end();
 std::optional<std::array<double,2>> bracket;
 for(;;) {
  first_ok=std::find_if(points.begin(),points.end(),compressed);
  const auto end_ok=std::find_if(points.rbegin(),points.rend(),compressed).base();
  auto right=points.end();
  const bool refine=trace && input.refine_energy_edges && remaining>pressure_iterations-32;
  if(first_ok==points.end()) {
   if(!trace || strict_unbracketed!=points.size())throw std::runtime_error("Automatic shock scan has no successful probes");
   budget->checkpoint();
   // A narrow temperature interval may fit entirely between two pressure
   // samples. Endpoint residuals guide sampling only, never a velocity.
   if(refine)for(auto it=points.begin()+1;it!=points.end();++it) {
    if((it-1)->energy==Sign::unknown || it->energy==Sign::unknown){right=points.end();break;}
    if((it-1)->energy==it->energy)continue;
    if(right!=points.end()){right=points.end();break;} // Multiple possible branches.
    right=it;
   }
  } else {
   // Recheck the ordered scan after every insertion. Neither a missing
   // energy root nor an expansion may separate two compressed states.
   double previous=-1;
   for(auto it=first_ok;it!=end_ok;++it) {
    if(!it->velocity)throw std::runtime_error("Automatic shock scan has an internal failed probe");
    const double value=*it->velocity;
    if(!std::isfinite(value)||value<=0 || value<=previous)throw std::runtime_error("Automatic shock scan is not strictly increasing");
    if(it!=first_ok && previous<=jump && value>=jump) {
     if(bracket)throw std::runtime_error("Automatic shock scan has multiple brackets");
     bracket=std::array<double,2>{(it-1)->pressure,it->pressure};
    }
    previous=value;
   }
   if(!refine || bracket)break;
   if(*first_ok->velocity>=jump && first_ok!=points.begin() && (first_ok-1)->energy!=Sign::unknown)
    right=first_ok;
   else if(previous<=jump && end_ok!=points.end() && end_ok->energy!=Sign::unknown)
    right=end_ok;
  }
  if(right==points.end())break;
  const double lo=(right-1)->pressure,hi=right->pressure,mid=lo+(hi-lo)/2;
  if(!(mid>lo && mid<hi))break;
  --remaining;
  points.insert(right,sample(mid));
 }
 if(first_ok==points.end())throw ShockAllSampledEnergyUnbracketed(remaining==pressure_iterations ?
  "All 33 sampled shock pressures have unbracketed energy roots; between samples is unsearched" :
  "Shock pressure scan did not bracket energy after additional pressure samples");
 // Only after excluding interior gaps do we know all expansions were at the edges.
 if(trace)trace->expansion_edges=expansions;
 // The first compressed sample can already exceed WS. Approach it from
 // the adjacent verified expansion, without assigning that state a speed.
 // Share the refinement budget so the fixed-size pressure trace still fits.
 const bool refined_energy=remaining<pressure_iterations;
 if(!bracket && trace && input.allow_expansion_edges && first_ok!=points.begin() &&
    (first_ok-1)->expansion && *first_ok->velocity>=jump) {
  double lo=(first_ok-1)->pressure,hi=first_ok->pressure,fast=*first_ok->velocity;
  for(unsigned i=0;i<32;++i) {
   const double mid=lo+(hi-lo)/2;
   if(!(lo<mid && mid<hi))break;
   --remaining;
   try {
    const double speed=pressure_probe(input,mid,data,budget,trace,ShockPressureStage::scan).particle_velocity_jump_m_s;
    if(speed>=fast)throw std::runtime_error("Automatic shock scan is not strictly increasing");
    if(speed<=jump) {bracket=std::array<double,2>{mid,hi};break;}
    hi=mid;fast=speed;
   } catch(const ShockExpansion&) {
    lo=mid;
    ++trace->expansion_edges;
   } catch(const ShockEnergyUnbracketed&) {
    break;
   }
  }
 }
 if(!bracket){
  if(trace){
   budget->checkpoint();
   if(refined_energy)
    throw ShockSampledVelocityUnbracketed("Automatic shock scan did not bracket velocity after additional pressure samples");
   if(remaining<pressure_iterations)
    throw ShockSampledVelocityUnbracketed("Automatic shock scan could not bracket velocity on the compression side of the expansion edge");
   throw ShockSampledVelocityUnbracketed("Automatic shock scan did not bracket velocity jump in 33 probes; between samples is unsearched");
  }
  throw std::runtime_error("Automatic shock scan did not bracket velocity jump");
 }
 auto request=input;request.budget=budget;
 auto result=calculate_manual({request,jump,(*bracket)[0],(*bracket)[1]},data,trace,remaining);
 result.scanned_pressure_range_Pa=std::array<double,2>{first,upper};
 if(trace && expansions)result.warnings.push_back("Verified expansion states were skipped at the edges of the pressure scan.");
 result.warnings.push_back("Automatic scan uses conservative gas pressure bounds; failed endpoint regions, behavior between probes, other roots and global uniqueness remain unverified.");
 return result;
}
}
ShockVelocityResult solve_shock_velocity(const ShockVelocityRequest& request,const std::vector<Species>& data){return calculate_manual(request,data,nullptr);}
ShockVelocityResult solve_shock_velocity_auto(const ShockRequest& input,double jump,const std::vector<Species>& data){return calculate_auto(input,jump,data,nullptr);}
ShockVelocityResult solve_shock_velocity_auto_strict(const ShockRequest& input,double jump,const std::vector<Species>& data,ShockPressureTrace& trace){
 trace.reset();
 auto save=[&](const char* text) noexcept {if(!text)return;size_t i=0;for(;i+1<trace.error.size()&&text[i];++i){unsigned char c=static_cast<unsigned char>(text[i]);trace.error[i]=(c>=32&&c<127)?static_cast<char>(c):'?';}trace.error[i]='\0';trace.error_truncated=text[i]!='\0';};
 try{auto result=calculate_auto(input,jump,data,&trace);if(input.budget)input.budget->checkpoint();trace.status=ShockPressureStatus::ok;return result;}
 catch(const CalculationCancelled& e){trace.interrupted=true;trace.interruption_reason=e.reason();trace.status=e.reason()==CalculationCancelled::Reason::deadline?ShockPressureStatus::deadline:ShockPressureStatus::cancelled;save(e.what());throw;}
 catch(const ShockSampledVelocityUnbracketed& e){trace.status=ShockPressureStatus::velocity_unbracketed;save(e.what());throw;}
 catch(const std::exception& e){trace.status=ShockPressureStatus::fatal;save(e.what());throw;}
 catch(...){trace.status=ShockPressureStatus::fatal;save("Non-standard exception");throw;}
}
}
