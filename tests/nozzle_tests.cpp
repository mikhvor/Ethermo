#include "nozzle.hpp"
#include "command.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool caught=false;try{f();}catch(const std::runtime_error&){caught=true;}check(caught,"invalid nozzle accepted");}
template<class F> void reject_weak(F f){try{f();}catch(const std::runtime_error& e){const std::string msg=e.what();check(msg.find("speed precision")!=std::string::npos||msg.find("not cooler")!=std::string::npos||msg.find("not positive")!=std::string::npos,"weak expansion rejected for unexpected reason");return;}throw std::runtime_error("weak expansion accepted with insufficient speed precision");}
void check_nasa_join(NozzleRequest q) {
 const auto& data=nasa_species();
 q.chamber.temperature_K=q.maximum_K=9000;q.minimum_K=1000;q.exit_pressure_Pa=10000;
 check(nozzle_nasa_6000_join(q.chamber,data,q.minimum_K,q.maximum_K),"missing NASA argon join");
 reject([&]{solve_nozzle(q,data);});
 q.split_nasa_6000=true;
 const auto crossed=[](const NozzleResult& result) {
  return std::any_of(result.warnings.begin(),result.warnings.end(),[](const auto& w){return w.find("6000 К")!=std::string::npos;});
 };
 // Even a copy of the NASA coefficients is not the installed NASA catalog.
 reject([&]{solve_nozzle(q,{find_species(data,"Ar")});});
 auto weak=q;weak.chamber.temperature_K=6000.1;weak.exit_pressure_Pa=199980;
 reject_weak([&]{solve_nozzle(weak,data);});
 for(bool ion:{false,true}) {
  auto probe=q;
  if(ion){probe.chamber.ionized=true;probe.chamber.candidates={"Ar","Ar+","e-"};}
  const auto exit=solve_nozzle(probe,data);
  check(crossed(exit) && std::abs(exit.exit.tp_result.temperature_K-(ion?2843.623238:2715.557949))<1e-4 &&
        std::abs(exit.velocity_m_s-(ion?2608.43770:2557.40285))<.001 &&
        std::abs(exit.exit.entropy_residual_J_per_K)<=1e-11*exit.exit.entropy_scale_J_per_K,
        "incorrect nozzle expansion through 6000 K");
  probe.exit_pressure_Pa=100000;
  check(!crossed(solve_nozzle(probe,data)),"reported a join above the outlet path");
  // Both intervals contain a root. Neither is the table boundary.
  probe.exit_pressure_Pa=ion?64737.377:72565.533;
  bool ambiguous=false;
  try{solve_nozzle(probe,data);}catch(const NozzleTemperatureAmbiguity& e) {
   const std::string text=e.what();
   ambiguous=text.find("5999.999")!=std::string::npos && text.find("6000.000")!=std::string::npos;
  }
  check(ambiguous,"lost one of two nozzle entropy roots");
  auto limited=probe;
  limited.minimum_K=5999.9994;
  const double cold=ion?5999.99956355:5999.99957479;
  const double hot=ion?6000.00040730:6000.00042547;
  for(double maximum:{cold+2e-7,5999.9999,6000.,hot-2e-7}) {
   limited.exit_maximum_K=maximum;
   const auto lower=solve_nozzle(limited,data);
   check(crossed(lower) && lower.chamber.temperature_K==9000 &&
         std::abs(lower.exit.tp_result.temperature_K-cold)<1e-6 &&
         lower.exit.tp_result.temperature_K<=maximum,"separate outlet interval lost the cold root");
  }
  limited.exit_maximum_K=cold-2e-7;
  reject([&]{solve_nozzle(limited,data);});
  limited.exit_maximum_K=hot+2e-7;
  ambiguous=false;
  try{solve_nozzle(limited,data);}catch(const NozzleTemperatureAmbiguity&){ambiguous=true;}
  check(ambiguous,"upper outlet limit hid an admissible second root");
  limited.minimum_K=cold+2e-7;
  limited.exit_maximum_K=hot-2e-7;
  reject([&]{solve_nozzle(limited,data);});
  limited.exit_maximum_K=hot+2e-7;
  const auto selected=solve_nozzle(limited,data);
  check(!crossed(selected) && std::abs(selected.exit.tp_result.temperature_K-hot)<1e-6,
        "explicit outlet interval lost the hot root");
  for(double minimum:{ion?5999.9995637:5999.9995749,5999.9999,std::nextafter(6000.,0.),6000.,6000.00001}) {
   probe.minimum_K=minimum;
   const auto upper=solve_nozzle(probe,data);
   check(!crossed(upper) && std::abs(upper.exit.tp_result.temperature_K-(ion?6000.0004073:6000.00042547))<1e-6,
         "explicit lower bound lost the hot nozzle root");
  }
  probe.minimum_K=ion?6000.0004075:6000.0004257;
  reject([&]{solve_nozzle(probe,data);});
  probe.minimum_K=6000.0006;
  reject([&]{solve_nozzle(probe,data);});
 }
}
void trace_cases(NozzleRequest req,const Species& h,const NozzleResult& reference) {
 // Identical heat capacity per H atom gives log(x_H2) = log(P/P0) - 1000
 // in the dilute limit. The analytic H expansion must remain unchanged.
 auto h2=h;h2.name="H2";h2.atoms[1]=2;
 h2.intervals[0].coefficients[2]=5;
 h2.intervals[0].coefficients[8]=-1000;
 req.chamber.candidates.push_back("H2");
 const std::vector<Species> gases{h,h2};
 reject([&]{solve_nozzle(req,gases);});
 req.chamber.allow_negligible_traces=true;
 const auto result=solve_nozzle(req,gases);
 const auto trace=[](const Result& state,const std::string& name){
  return std::any_of(state.amounts.begin(),state.amounts.end(),[&](const Amount& a){
   return a.name==name && a.trace && a.moles==0 && std::isfinite(a.log_trace_moles);
  });
 };
 const auto warnings=[](const NozzleResult& nozzle,const std::string& name){
  return std::count_if(nozzle.warnings.begin(),nozzle.warnings.end(),[&](const auto& w){return w.find(name)!=std::string::npos;});
 };
 check(trace(result.chamber,"H2") && trace(result.exit.tp_result,"H2") && warnings(result,"H2")==2,
       "missing chamber or exit gas trace");
 check(std::abs(result.velocity_m_s/reference.velocity_m_s-1)<1e-6 &&
       std::abs(result.mass_flux_kg_m2_s/reference.mass_flux_kg_m2_s-1)<1e-6 &&
       std::abs(result.exit.entropy_residual_J_per_K)<1e-5,"neutral traces changed nozzle balances");
 const auto verify=[&](const Result& state){verify_nozzle_equilibrium(state,req.chamber,gases,nullptr);};
 req.chamber.allow_negligible_traces=false;
 reject([&]{verify(result.chamber);});
 req.chamber.allow_negligible_traces=true;
 for(double invalid:{0.,std::numeric_limits<double>::quiet_NaN()}) {
  auto corrupted=result.chamber;
  for(auto& a:corrupted.amounts)if(a.trace)a.log_trace_moles=invalid;
  reject([&]{verify(corrupted);});
 }
 auto corrupted=result.chamber;
 for(auto& a:corrupted.amounts)if(a.trace)a.moles=1e-30;
 reject([&]{verify(corrupted);});
 // log(x_H2) near -850 at the lower P,S probe, but above -600 in
 // the chamber and at the accepted exit. Only the search should warn.
 h2.intervals[0].coefficients[8]=0;
 h2.intervals[0].coefficients[7]=850000;
 const auto probe=solve_nozzle(req,{h,h2});
 check(!trace(probe.chamber,"H2") && !trace(probe.exit.tp_result,"H2") && warnings(probe,"H2")==1,
       "lost or duplicated P,S trace warning");
 // Both charges vanish on exponentiation. The separate log amounts
 // must still cancel in the chamber and throughout the P,S search.
 auto plus=h;plus.name="H+";plus.charge=1;plus.intervals[0].coefficients[8]=-2000;
 auto electron=h;electron.name="e-";electron.atoms={};electron.charge=-1;
 const std::vector<Species> ions{h,plus,electron};
 req.chamber.candidates={"H","H+","e-"};req.chamber.ionized=true;
 const auto ion=solve_nozzle(req,ions);
 for(const auto* state:{&ion.chamber,&ion.exit.tp_result})
  check(trace(*state,"H+") && trace(*state,"e-") && state->charge_residual_mol==0,"missing balanced trace charges");
 corrupted=ion.chamber;
 for(auto& a:corrupted.amounts)if(a.name=="e-")a.log_trace_moles+=.01;
 reject([&]{verify_nozzle_equilibrium(corrupted,req.chamber,ions,nullptr);});
 corrupted=ion.chamber;corrupted.ionized=false;req.chamber.ionized=false;
 reject([&]{verify_nozzle_equilibrium(corrupted,req.chamber,ions,nullptr);});
}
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
 auto fixed=req;
 fixed.chamber.candidates.clear();
 fixed.chamber.fixed_species={{"H",1}};
 const auto constrained=solve_nozzle(fixed,data);
 check(std::abs(constrained.exit.tp_result.temperature_K-t)<.001 &&
       constrained.chamber.amounts.at(0).moles==1 && constrained.exit.tp_result.amounts.at(0).moles==1,
       "fully specified nozzle gas");
 fixed.chamber.fixed_species.front().second=std::nextafter(1.,0.);
 reject([&]{verify_nozzle_equilibrium(constrained.chamber,fixed.chamber,data,nullptr);});
 const double volume=gas_constant*t/req.exit_pressure_Pa/req.basis_kg;
 check(std::abs(v.specific_area_m2_s_kg/(volume/speed)-1)<1e-6,"specific area");
 check(std::abs(v.mass_flux_kg_m2_s*v.specific_area_m2_s_kg-1)<1e-12,"mass flux");
 check(std::abs(v.vacuum_velocity_m_s-(speed+req.exit_pressure_Pa*volume/speed))<.01,"vacuum velocity");
 check(std::abs(v.vacuum_isp_s*9.80665-v.vacuum_velocity_m_s)<1e-9,"isp units");
 check(std::abs(v.chamber.properties.entropy_J_per_K-v.exit.tp_result.properties.entropy_J_per_K)<1e-5,"entropy");
 trace_cases(req,h,v);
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
 check_nasa_join(argon);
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
 // Restricting PA to the colder fit cannot bypass an unchecked join
 // between that fit and the known chamber.
 auto outlet=req;outlet.exit_maximum_K=1490;
 reject([&]{solve_nozzle(outlet,data);});
 outlet.exit_maximum_K=std::numeric_limits<double>::quiet_NaN();
 reject([&]{solve_nozzle(outlet,{h});});
 data={h};auto plus=h;plus.name="H+";plus.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};data.push_back(plus);data.push_back(electron);
 bad=req;bad.chamber.ionized=true;bad.chamber.candidates={"H","H+","e-"};
 const auto ion=solve_nozzle(bad,data);check(ion.chamber.ionized&&ion.exit.tp_result.ionized&&std::abs(ion.exit.entropy_residual_J_per_K)<1e-5,"ion expansion");
}
}
int main(){try{run();std::cout<<"Nozzle tests passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
