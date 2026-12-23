#include "nozzle.hpp"
#include "command.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool caught=false;try{f();}catch(const std::runtime_error&){caught=true;}check(caught,"invalid nozzle accepted");}
template<class F> void reject_weak(F f){try{f();}catch(const std::runtime_error& e){const std::string msg=e.what();check(msg.find("speed precision")!=std::string::npos||msg.find("not cooler")!=std::string::npos||msg.find("not positive")!=std::string::npos,"weak expansion rejected for unexpected reason");return;}throw std::runtime_error("weak expansion accepted with insufficient speed precision");}
void run(){
 Interval interval{500,3000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};
 std::vector<Species> data{h};
 NozzleRequest req;req.chamber={2000,200000,{}, {"H"},false};req.chamber.element_moles[1]=1;
 req.exit_pressure_Pa=100000;req.minimum_K=1000;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 const auto v=solve_nozzle(req,data);
 const double t=2000*std::pow(.5,.4),speed=std::sqrt(2*2.5*gas_constant*(2000-t)/req.basis_kg);
 check(std::abs(v.exit.tp_result.temperature_K-t)<.001,"analytic isentropic temperature");
 check(std::abs(v.velocity_m_s/speed-1)<1e-6,"analytic velocity");
 const double volume=gas_constant*t/req.exit_pressure_Pa/req.basis_kg;
 check(std::abs(v.specific_area_m2_s_kg/(volume/speed)-1)<1e-6,"specific area");
 check(std::abs(v.mass_flux_kg_m2_s*v.specific_area_m2_s_kg-1)<1e-12,"mass flux");
 check(std::abs(v.vacuum_velocity_m_s-(speed+req.exit_pressure_Pa*volume/speed))<.01,"vacuum velocity");
 check(std::abs(v.vacuum_isp_s*9.80665-v.vacuum_velocity_m_s)<1e-9,"isp units");
 check(std::abs(v.chamber.properties.entropy_J_per_K-v.exit.tp_result.properties.entropy_J_per_K)<1e-5,"entropy");
 // The analytic speed tends to zero as P2 approaches P1. The P,S entropy
 // stopping tolerance can otherwise make this speed tens of times too large.
 auto weak=req;weak.exit_pressure_Pa=req.chamber.pressure_Pa*(1-1e-10);reject_weak([&]{solve_nozzle(weak,data);});
 weak.maximum_K=weak.chamber.temperature_K;reject_weak([&]{solve_nozzle(weak,data);});
 auto moderate=req;moderate.exit_pressure_Pa=.99*moderate.chamber.pressure_Pa;
 const auto moderate_state=solve_nozzle(moderate,data);
 const double moderate_t=2000*std::pow(.99,.4);
 const double moderate_speed=std::sqrt(2*2.5*gas_constant*(2000-moderate_t)/req.basis_kg);
 check(std::abs(moderate_state.velocity_m_s/moderate_speed-1)<5e-5,"moderate expansion speed precision");
 // With the ordinary P,S tolerance this high-pressure sample could
 // not pass the speed precision check near a cold nitrogen throat.
 NozzleRequest cold; cold.chamber={1100,200000,{}, {"N2","N"},false};
 cold.chamber.element_moles[3]=2; cold.basis_kg=*element_basis_kg(cold.chamber.element_moles);
 cold.minimum_K=1000; cold.maximum_K=4000; cold.exit_pressure_Pa=.98*cold.chamber.pressure_Pa;
 const auto precise=solve_nozzle(cold,nasa_species());
 check(precise.velocity_m_s>0 && std::abs(precise.exit.entropy_residual_J_per_K)<=1e-11*precise.exit.entropy_scale_J_per_K,
       "refine entropy for small nozzle energy drop");
 // The 1000 K polynomial mismatch dominates this tiny energy drop,
 // including when the upper endpoint falls exactly on the join.
 auto argon=cold;
 argon.chamber.candidates={"Ar"};
 argon.chamber.element_moles={};
 argon.chamber.element_moles[element_index("Ar").value()]=1;
 argon.basis_kg=*element_basis_kg(argon.chamber.element_moles);
 argon.minimum_K=300;argon.maximum_K=1100;argon.exit_pressure_Pa=199996;
 for(double t:{1000.,1000.002}){
  argon.chamber.temperature_K=t;
  reject_weak([&]{solve_nozzle(argon,nasa_species());});
 }
 argon.chamber.temperature_K=1001;
 const auto same_fit=solve_nozzle(argon,nasa_species());
 const double drop=1001*(-std::expm1(.4*std::log(199996./200000.)));
 check(std::abs(same_fit.velocity_m_s/std::sqrt(5*gas_constant*drop/argon.basis_kg)-1)<5e-5,
       "weak expansion on one polynomial");
 auto bad=req;bad.exit_pressure_Pa=bad.chamber.pressure_Pa;reject([&]{solve_nozzle(bad,data);});
 bad=req;bad.basis_kg*=2;reject([&]{solve_nozzle(bad,data);});
 bad=req;bad.maximum_K=1999;reject([&]{solve_nozzle(bad,data);});
 bad=req;bad.minimum_K=1800;reject([&]{solve_nozzle(bad,data);});
 bad=req;bad.chamber.fixed_species={{"H",.1}};reject([&]{solve_nozzle(bad,data);});
 bad=req;bad.chamber.volume_m3=1;reject([&]{solve_nozzle(bad,data);});
 CalculationBudget budget;budget.cancel();bad=req;bad.budget=&budget;bool cancelled=false;try{solve_nozzle(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 bad=req;bad.chamber.budget=&budget;cancelled=false;try{solve_nozzle(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"chamber cancellation");
 CalculationBudget other;bad=req;bad.budget=&other;bad.chamber.budget=&budget;reject([&]{solve_nozzle(bad,data);});
 auto solid=h;solid.name="H(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-100000;data.push_back(solid);bad=req;bad.chamber.candidates.push_back("H(s)");reject([&]{solve_nozzle(bad,data);});
 auto broken=h;broken.intervals[0].maximum_K=1500;auto upper=interval;upper.minimum_K=1500;upper.coefficients[8]=10;broken.intervals.push_back(upper);data={broken};reject([&]{solve_nozzle(req,data);});
 data={h};auto plus=h;plus.name="H+";plus.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};data.push_back(plus);data.push_back(electron);
 bad=req;bad.chamber.ionized=true;bad.chamber.candidates={"H","H+","e-"};
 const auto ion=solve_nozzle(bad,data);check(ion.chamber.ionized&&ion.exit.tp_result.ionized&&std::abs(ion.exit.entropy_residual_J_per_K)<1e-5,"ion expansion");
}
}
int main(){try{run();std::cout<<"Nozzle tests passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
