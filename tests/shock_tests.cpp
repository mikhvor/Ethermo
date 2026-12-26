#include "shock.hpp"
#include "command.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool failed=false;try{f();}catch(const std::runtime_error&){failed=true;}check(failed,"invalid shock accepted");}
void check_condensed_shock(){
 // Equal standard chemical potentials for C(g) and C(s) fix the carbon
 // partial pressure at 1 bar. H supplies the remaining 2 bar at equilibrium.
 Interval fit{200,2000,{}};fit.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{fit},false,0,"analytic"};
 Species c{"C",{1,0,0,0},false,{fit},false,0,"analytic"};
 auto solid=c;solid.name="C(s)";solid.condensed=true;
 auto inactive=solid;inactive.name="C(s2)";inactive.intervals[0].coefficients[8]=-1;
 const std::vector<Species> data{h,c,solid,inactive};
 ElementVector feed{1.5,1,0,0};
 const double n=1/(*element_basis_kg(feed));feed[0]*=n;feed[1]*=n;
 const double t=400,p1=standard_pressure,p2=3*p1;
 const double v2=1.5*n*gas_constant*t/p2,v1=1.5*v2;
 const double h2=6.25*n*gas_constant*t,s2=n*gas_constant*(6.25*std::log(t)-std::log(2.));
 const double h1=h2-p2*v2-.5*(p1+p2)*(v1-v2)+p1*v1;
 ShockRequest q{p1,h1,v1,p2,350,450,feed,{"H","C","C(s)","C(s2)"},false};
 reject([&]{solve_shock_ps(q,data);});
 q.allow_condensed=true;
 const auto wave=solve_shock_ps(q,data);
 const auto& tp=wave.tp_result;
 check(std::abs(tp.temperature_K-t)<1e-5 && std::abs(wave.hugoniot_residual_J_kg)<1e-9*wave.energy_scale_J_kg,
       "mixed-phase shock energy");
 check(std::abs(tp.properties.ideal_gas_volume_m3/v2-1)<1e-8 &&
       std::abs(wave.particle_velocity_jump_m_s/std::sqrt((p2-p1)*(v1-v2))-1)<1e-8,"condensate counted as gas");
 check(std::abs(tp.properties.enthalpy_J/h2-1)<1e-8 && std::abs(tp.properties.entropy_J_per_K/s2-1)<1e-8,
       "incorrect pure condensate or gas mixing properties");
 const auto amount=[](const Result& x,const char* name,bool condensed){
  for(const auto& a:x.amounts)if(a.name==name && a.condensed==condensed)return a.moles;
  throw std::runtime_error("missing shock phase");
 };
 check(std::abs(amount(tp,"H",false)/n-1)<1e-8 && std::abs(amount(tp,"C",false)/n-.5)<1e-8 &&
       std::abs(amount(tp,"C(s)",true)/n-1)<1e-8 && amount(tp,"C(s2)",true)==0,"incorrect gas/solid equilibrium");
 check(std::any_of(wave.warnings.begin(),wave.warnings.end(),[](const auto& text){
  return text.find("gas volume")!=std::string::npos && text.find("condensate volume")!=std::string::npos;
 }),"missing gas volume warning");

 // A valid energy root at zero gas volume cannot serve as the downstream state.
 auto liquid=q;
 liquid.element_moles={1,0,0,0};
 const double carbon_moles=1/(*element_basis_kg(liquid.element_moles));
 liquid.element_moles[0]=carbon_moles;
 liquid.candidates={"C","C(s)"};
 liquid.initial_enthalpy_J_kg=2.5*carbon_moles*gas_constant*t
     +.5*(p1-p2)*liquid.initial_volume_m3_kg;
 bool gas_required=false;
 try{(void)solve_shock_ps(liquid,data);}
 catch(const std::runtime_error& ex){gas_required=std::string(ex.what())=="Shock final state requires a gas phase";}
 check(gas_required,"zero gas accepted as the final shock state");

 // A forged endpoint must fail validation before the energy bracket is tested.
 const auto invalid=[&](auto mutate){
  unsigned probes=0;
  reject([&]{solve_shock_ps_with_evaluator(q,data,[&](double temperature){
   auto x=solve(Request{temperature,p2,feed,q.candidates,false},data);
   mutate(x);++probes;return x;
  });});
  check(probes==1,"invalid mixed-phase equilibrium passed endpoint validation");
 };
 invalid([](Result& x){x.max_kkt_residual=1;});
 invalid([](Result& x){x.properties.ideal_gas_volume_m3*=5./3.;});
 invalid([](Result& x){x.properties.enthalpy_J+=10000;});
 invalid([](Result& x){x.properties.entropy_J_per_K+=10000;});
 // Keep H, S and the gas volume consistent with the forged carbon surplus.
 invalid([&](Result& x){
  for(auto& a:x.amounts)if(a.name==solid.name)a.moles+=n;
  x.properties.enthalpy_J+=n*2.5*gas_constant*x.temperature_K;
  x.properties.entropy_J_per_K+=n*2.5*gas_constant*std::log(x.temperature_K);
 });
 // Removing or relabelling a zero-amount phase preserves every bulk balance.
 invalid([&](Result& x){for(auto& a:x.amounts)if(a.name==inactive.name)a.condensed=false;});
 invalid([&](Result& x){
  x.amounts.erase(std::remove_if(x.amounts.begin(),x.amounts.end(),[&](const auto& a){return a.name==inactive.name;}),x.amounts.end());
 });
 q.allow_negligible_traces=true;
 invalid([&](Result& x){
  for(auto& a:x.amounts)if(a.name==inactive.name){a.trace=true;a.log_trace_moles=-1000;}
 });
}
void check_trace_shock(ShockRequest q,const Species& h){
 // At the 400 K root, entropy offsets suppress H2 or the H+/e- pair
 // without changing the bulk enthalpy or the shock jump.
 auto dimer=h;dimer.name="H2";dimer.atoms[1]=2;dimer.intervals[0].coefficients[8]=-1000;
 auto ion=h;ion.name="H+";ion.charge=1;ion.intervals[0].coefficients[8]=-2000;
 Species electron{"e-",{},false,h.intervals,false,0,"analytic",-1};
 const std::vector<Species> data{h,dimer,ion,electron};
 const double mu_h=2.5*(1-std::log(q.minimum_K))+std::log(q.final_pressure_Pa/standard_pressure);
 for(bool plasma:{false,true}){
  q.ionized=plasma;
  q.candidates=plasma?std::vector<std::string>{"H","H+","e-"}:std::vector<std::string>{"H","H2"};
  q.allow_negligible_traces=true;
  const auto state=solve_shock_ps(q,data).tp_result;
  check(state.amounts.size()==q.candidates.size() && !state.amounts[0].trace,"shock trace inventory");
  const double log_moles=std::log(q.element_moles[1])-1000+(plasma?-.5:1.)*mu_h;
  for(size_t i=1;i<state.amounts.size();++i){
   const auto& a=state.amounts[i];
   check(a.name==q.candidates[i] && a.trace && a.moles==0 &&
         std::abs(a.log_trace_moles-log_moles)<1e-8,"incorrect shock gas trace");
  }
  const auto invalid=[&](Result trial){
   reject([&]{solve_shock_ps_with_evaluator(q,data,[&](double){return trial;});});
  };
  q.allow_negligible_traces=false;
  invalid(state);
  q.allow_negligible_traces=true;
  auto x=state;x.amounts[1].moles=1e-40;invalid(x);
  x=state;x.amounts[1].log_trace_moles=std::numeric_limits<double>::quiet_NaN();invalid(x);
  x=state;x.amounts[1].log_trace_moles=0;invalid(x);
  if(plasma){
   check(std::abs(state.amounts[1].log_trace_moles-state.amounts[2].log_trace_moles)<1e-9,
         "shock trace charge balance");
   x=state;x.amounts[2].log_trace_moles+=.001;invalid(x);
   x=state;x.amounts[2].trace=false;invalid(x);
  }
 }
}
void run(){
 check_condensed_shock();
 Interval interval{200,2000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};std::vector<Species> data{h};
 ElementVector atom{};atom[1]=1;const double mol=1/(*element_basis_kg(atom));atom[1]=mol;
 const double t1=300,p1=100000,p2=200000,v1=mol*gas_constant*t1/p1;
 ShockRequest r{p1,2.5*mol*gas_constant*t1,v1,p2,350,450,atom,{"H"},false};
 auto v=solve_shock_ps(r,data);check(std::abs(v.tp_result.temperature_K-400)<1e-5,"temperature");
 check(std::abs(v.tp_result.properties.ideal_gas_volume_m3-v1/1.5)<1e-8*v1,"volume");
 check(std::abs(v.hugoniot_residual_J_kg)<1e-9*v.energy_scale_J_kg,"Hugoniot");
 const double dv=v1-v.tp_result.properties.ideal_gas_volume_m3,flux=std::sqrt((p2-p1)/dv);
 check(std::abs(v.particle_velocity_jump_m_s-flux*dv)<1e-9*flux*dv,"particle velocity");
 check(std::abs(v.shock_speed_m_s-flux*v1)<1e-9*flux*v1,"shock speed");
 auto boundary=r;boundary.minimum_K=boundary.maximum_K=400;
 reject([&]{solve_shock_ps(boundary,data);});
 boundary.check_boundary=true;
 check_trace_shock(boundary,h);
 const auto exact=solve_shock_ps(boundary,data);
 check(!exact.expansion && exact.tp_result.temperature_K==400 &&
       std::abs(exact.particle_velocity_jump_m_s/(flux*dv)-1)<1e-9 &&
       std::abs(exact.hugoniot_residual_J_kg)<1e-9*exact.energy_scale_J_kg,"boundary compression");
 boundary.minimum_K=boundary.maximum_K=395;
 bool missed=false;try{(void)solve_shock_ps(boundary,data);}catch(const ShockEnergyUnbracketed&){missed=true;}
 check(missed,"off-target boundary was not classified as an energy miss");
 // A near-zero pressure jump used to be accepted at the lower endpoint
 // because its residual was scaled by the absolute enthalpy reference.
 auto weak=r;weak.final_pressure_Pa=p1*(1+1e-10);weak.minimum_K=300;weak.maximum_K=301;
 bool unresolved=false;try{(void)solve_shock_ps(weak,data);}catch(const std::runtime_error& e){unresolved=std::string(e.what()).find("below numerical resolution")!=std::string::npos;}
 check(unresolved,"unresolved weak shock was accepted");
 // A resolvable compression must still recover the relative jump and both
 // velocities; this tests the small difference, not only the bulk temperature.
 auto mild=r;mild.final_pressure_Pa=p1*1.01;mild.minimum_K=300;mild.maximum_K=302;
 auto mild_result=solve_shock_ps(mild,data);const double ratio=1.01,gamma=5./3.;
 const double compression=((gamma+1)*ratio+(gamma-1))/((gamma-1)*ratio+(gamma+1));
 const double exact_dv=v1*(1-1/compression),exact_flux=std::sqrt((mild.final_pressure_Pa-p1)/exact_dv);
 const double got_dv=v1-mild_result.tp_result.properties.ideal_gas_volume_m3;
 check(std::abs(got_dv/exact_dv-1)<1e-6,"mild shock volume jump");
 check(std::abs(mild_result.particle_velocity_jump_m_s/(exact_flux*exact_dv)-1)<1e-6,"mild shock particle velocity");
 check(std::abs(mild_result.shock_speed_m_s/(exact_flux*v1)-1)<1e-6,"mild shock front velocity");
 auto bad=r;bad.final_pressure_Pa=p1;reject([&]{solve_shock_ps(bad,data);});
 // A converged energy root on the expanding branch has a distinct outcome.
 auto expansion=r;expansion.initial_volume_m3_kg=.5*v.tp_result.properties.ideal_gas_volume_m3;
 expansion.initial_enthalpy_J_kg=v.internal_energy_J_kg+p1*expansion.initial_volume_m3_kg
    -.5*(p1+p2)*(expansion.initial_volume_m3_kg-v.tp_result.properties.ideal_gas_volume_m3);
 bool expanded=false;try{(void)solve_shock_ps(expansion,data);}catch(const ShockExpansion&){expanded=true;}
 check(expanded,"verified expansion was not classified");
 expansion.allow_expansion_state=true;
 const auto state=solve_shock_ps(expansion,data);
 check(state.expansion && std::abs(state.tp_result.temperature_K-400)<1e-5 &&
       std::abs(state.tp_result.properties.enthalpy_J/(2.5*mol*gas_constant*400)-1)<1e-8 &&
       std::abs(state.tp_result.properties.ideal_gas_volume_m3/(2*expansion.initial_volume_m3_kg)-1)<1e-8 &&
       std::abs(state.hugoniot_residual_J_kg)<1e-9*state.energy_scale_J_kg,"verified expansion state lost");
 bad=r;bad.initial_volume_m3_kg=.01;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.minimum_K=500;bad.maximum_K=600;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.element_moles[1]/=2;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.candidates.push_back("H");reject([&]{solve_shock_ps(bad,data);});
 auto solid=h;solid.name="H(s)";solid.condensed=true;auto phases=data;phases.push_back(solid);bad=r;bad.candidates.push_back(solid.name);reject([&]{solve_shock_ps(bad,phases);});
 bad.allow_condensed=true;bad.candidates={solid.name};reject([&]{solve_shock_ps(bad,phases);});
 auto forged=[&](double t){return solve(Request{t,p2,atom,{"H"},false},data);};
 auto fixed=r;
 fixed.fixed_species={{"H",mol}};
 reject([&]{solve_shock_ps(fixed,data);}); // same species in the free list
 fixed.candidates.clear();
 const auto only=solve_shock_ps(fixed,data);
 check(only.tp_result.amounts.size()==1 && only.tp_result.amounts[0].moles==mol &&
       std::abs(only.tp_result.temperature_K-400)<1e-5,"fully specified shock");
 fixed.fixed_species.front().second=std::nextafter(mol,0.);
 // The elemental tolerance alone cannot detect this mismatch.
 reject([&]{solve_shock_ps_with_evaluator(fixed,data,forged);});
 reject([&]{solve_shock_ps_with_evaluator(r,data,[&](double t){auto x=forged(t);x.properties.ideal_gas_volume_m3*=2;return x;});});
 reject([&]{solve_shock_ps_with_evaluator(r,data,[&](double t){auto x=forged(t);x.properties.enthalpy_J+=10000;return x;});});
 reject([&]{solve_shock_ps_with_evaluator(r,data,[&](double t){auto x=forged(t);x.properties.entropy_J_per_K+=10000;return x;});});
 reject([&]{solve_shock_ps_with_evaluator(r,data,[&](double t){auto x=forged(t);x.amounts[0].moles*=.5;return x;});});
 auto discontinuous=h;discontinuous.intervals[0].maximum_K=400;auto second=interval;second.minimum_K=400;second.coefficients[8]=10;discontinuous.intervals.push_back(second);reject([&]{solve_shock_ps(r,{discontinuous});});
 CalculationBudget budget;budget.cancel();bad=r;bad.budget=&budget;bool cancelled=false;try{solve_shock_ps(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 auto ion=h;ion.name="H+";ion.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};auto plasma=std::vector<Species>{h,ion,electron};bad=r;bad.ionized=true;bad.candidates={"H","H+","e-"};auto base=solve(Request{400,p2,atom,bad.candidates,true},plasma);double volume=base.properties.ideal_gas_volume_m3;bad.initial_volume_m3_kg=volume*1.5;double target=base.properties.enthalpy_J-p2*volume-.5*(p1+p2)*(bad.initial_volume_m3_kg-volume)+p1*bad.initial_volume_m3_kg;bad.initial_enthalpy_J_kg=target;auto ion_result=solve_shock_ps(bad,plasma);check(std::abs(ion_result.tp_result.temperature_K-400)<1e-4,"ion temperature");double pos=0,neg=0;for(const auto& a:ion_result.tp_result.amounts){if(a.charge>0)pos+=a.moles*a.charge;if(a.charge<0)neg-=a.moles*a.charge;}check(pos>0&&neg>0&&std::abs(pos-neg)<1e-9*std::max(pos,neg),"ion charge");
 reject([&]{solve_shock_ps_with_evaluator(bad,plasma,[&](double t){auto x=solve(Request{t,p2,atom,bad.candidates,true},plasma);for(auto& a:x.amounts)if(a.name=="e-")a.moles*=2;return x;});});
}
}
int main(){try{run();std::cout<<"Shock tests passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
