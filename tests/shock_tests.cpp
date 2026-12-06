#include "shock.hpp"
#include "command.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool failed=false;try{f();}catch(const std::runtime_error&){failed=true;}check(failed,"invalid shock accepted");}
void run(){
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
 bad=r;bad.initial_volume_m3_kg=.01;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.minimum_K=500;bad.maximum_K=600;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.element_moles[1]/=2;reject([&]{solve_shock_ps(bad,data);});
 bad=r;bad.candidates.push_back("H");reject([&]{solve_shock_ps(bad,data);});
 auto solid=h;solid.name="H(s)";solid.condensed=true;auto phases=data;phases.push_back(solid);bad=r;bad.candidates.push_back(solid.name);reject([&]{solve_shock_ps(bad,phases);});
 auto forged=[&](double t){return solve(Request{t,p2,atom,{"H"},false},data);};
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
