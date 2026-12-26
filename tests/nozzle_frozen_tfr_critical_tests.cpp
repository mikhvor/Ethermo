#include "nozzle_frozen.hpp"
#include "command.hpp"
#include "dos_parser.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool ok=false;try{f();}catch(const std::runtime_error&){ok=true;}check(ok,"invalid Tfr critical request accepted");}
int main(){try{
 Interval interval{100,3000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};std::vector<Species> data{h};
 NozzleRequest req;req.chamber={2000,200000,{}, {"H"},false};req.chamber.element_moles[1]=1;req.minimum_K=100;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 const std::vector<FrozenThroatTarget> targets{{FrozenThroatTargetKind::pressure_Pa,50000},{FrozenThroatTargetKind::area_ratio,2}};
 const auto zero=solve_nozzle_frozen_tfr_critical(req,0,{{FrozenThroatTargetKind::area_ratio,1}},data);
 check(zero.sections.size()==1 && bool(zero.sections[0].equilibrium) && !zero.sections[0].frozen,"Tfr zero area one must return the equilibrium throat");
 // With only atomic H the element balance fixes the entire path.
 // Tfr just above or below the sonic point must preserve the same maximum.
 for(double tfr:{1499.,1500.,1501.}) {
  const auto x=solve_nozzle_frozen_tfr_critical(req,tfr,targets,data);
  check(x.freeze_point && x.throat.equilibrium && x.sound_speed_m_s,"invariant throat not verified");
  check(std::abs(x.throat.equilibrium->exit.tp_result.temperature_K-1500)<.01,"wrong sonic temperature");
  check(std::abs(x.throat.equilibrium->mass_flux_kg_m2_s-zero.throat.equilibrium->mass_flux_kg_m2_s)<1e-6,
        "freezing unchanged gas changed maximum flux");
  check(x.sections.size()==2 && std::abs(*x.sections[1].actual_area_ratio-2)<1e-4,"missing outlet");
  for(const auto& section:x.sections)
   check(section.frozen && section.frozen->exit.amounts.size()==1 &&
         std::abs(section.frozen->exit.amounts.front().moles-1)<1e-9,"composition changed after throat");
 }
 auto truncated=req;truncated.minimum_K=1000;
 bool outside_rejected=false;try{(void)solve_nozzle_frozen_tfr_critical(truncated,1100,{{FrozenThroatTargetKind::pressure_Pa,42000}},data);}catch(const std::runtime_error& e){outside_rejected=std::string(e.what()).find("outside the verified trajectory range")!=std::string::npos;}
 check(outside_rejected,"pressure below reduced verified interval must not be classified equilibrium");
 auto within=solve_nozzle_frozen_tfr_critical(truncated,1100,{{FrozenThroatTargetKind::pressure_Pa,60000}},data);
 check(within.sections[0].equilibrium && within.sections[0].equilibrium->exit.tp_result.temperature_K>1100,"verified equilibrium exit");
 bool below_scan_rejected=false;try{(void)solve_nozzle_frozen_tfr_critical(req,200,{{FrozenThroatTargetKind::pressure_Pa,1000}},data);}catch(const std::runtime_error& e){below_scan_rejected=std::string(e.what()).find("outside the verified trajectory range")!=std::string::npos;}
 check(below_scan_rejected,"pressure below 0.01 P0 must not bypass verified interval");
 frozen_tfr_equilibrium_guard_for_test(60000,50000,1200,1100);
 reject([]{frozen_tfr_equilibrium_guard_for_test(60000,50000,1099,1100);});
 reject([]{frozen_tfr_equilibrium_guard_for_test(40000,50000,1200,1100);});
 for(double tfr:{0.,1600.,1900.,2000.,2100.}) {
  auto x=solve_nozzle_frozen_tfr_critical(req,tfr,targets,data);check(x.sections.size()==2,"section count");
  check(bool(x.throat.equilibrium)!=bool(x.throat.frozen),"throat type");
  check(bool(x.sections[0].equilibrium)!=bool(x.sections[0].frozen),"exit type");
  const double ratio=*x.sections[1].actual_area_ratio;check(std::abs(ratio-2)<1e-4,"area residual");
  if(tfr==2000.)check(bool(x.throat.equilibrium)&&bool(x.sections[0].frozen),"Tfr=T0 special ASTRA mode");
  if(tfr==2100.)check(bool(x.throat.equilibrium)&&bool(x.sections[0].equilibrium),"Tfr above chamber");
 }
 reject([&]{(void)solve_nozzle_frozen_tfr_critical(req,-1,targets,data);});
 reject([&]{(void)solve_nozzle_frozen_tfr_critical(req,1800,{{FrozenThroatTargetKind::area_ratio,.9}},data);});
 const auto mixture=parse_dos("<Noion>P=.2,T=3500,(50%H2),(50%O2);");
 NozzleRequest real;real.chamber={3500,200000,mixture.elements,{"H2","O2","H2O","H","O","OH"},false};real.minimum_K=1200;real.maximum_K=4000;real.basis_kg=1;
 const auto original=nasa_species();
 for(const double boundary:{3300.,3400.,3500.,3500.1}) {
  auto x=solve_nozzle_frozen_tfr_critical(real,boundary,{{FrozenThroatTargetKind::pressure_Pa,50000},{FrozenThroatTargetKind::area_ratio,2},{FrozenThroatTargetKind::area_ratio,4}},original);
  check(x.sections.size()==3&&x.sections[0].frozen.has_value()==(boundary<=3500),"H/O branch selection");
  const bool frozen_critical=boundary==3400;
  check(x.throat.frozen.has_value()==frozen_critical,"H/O critical type");
  if(frozen_critical){check(!x.sound_speed_m_s,"frozen state falsely sonic");check(std::abs(x.throat.frozen->exit.enthalpy_J-x.reference_enthalpy_J)<.01*std::abs(x.reference_enthalpy_J),"critical H residual");}
  if(boundary==3300)check(std::abs(x.throat.equilibrium->exit.tp_result.pressure_Pa-115223)<2000,"ASTRA equilibrium throat");
  if(boundary==3400)check(std::abs(x.throat.frozen->exit.pressure_Pa-114879)<2000 && std::abs(x.throat.frozen->exit.temperature_K-3217.73)<70,"ASTRA frozen throat");
  if(boundary==3500){check(std::abs(x.sections[1].frozen->exit.pressure_Pa-18223.6)<500,"ASTRA frozen chamber FOTH");check(std::abs(x.sections[2].frozen->exit.pressure_Pa-5852.2)<300,"ASTRA frozen chamber DOTH");}
 }
 const double reactive_throat=solve_nozzle_frozen_tfr_critical(real,0,{},original).throat.equilibrium->exit.tp_result.temperature_K;
 bool ambiguous=false;
 try{(void)solve_nozzle_frozen_tfr_critical(real,reactive_throat,{{FrozenThroatTargetKind::pressure_Pa,50000}},original);}
 catch(const std::runtime_error& e){ambiguous=std::string(e.what()).find("Tfr too close")!=std::string::npos;}
 check(ambiguous,"changing gas mixture accepted at coincident Tfr");
 auto near_chamber=solve_nozzle_frozen_tfr_critical(real,3499.9,{{FrozenThroatTargetKind::pressure_Pa,50000}},original);
 check(near_chamber.freeze_point&&near_chamber.sections[0].frozen,"near-chamber freeze missing");
 check(std::abs(near_chamber.freeze_point->state.pressure_Pa-199936.000869)<3,"near-chamber freeze pressure");
 check(std::abs(near_chamber.freeze_point->entropy_residual_J_per_K)<1e-4,"near-chamber entropy balance");
 CalculationBudget budget;budget.cancel();req.budget=&budget;bool cancelled=false;try{(void)solve_nozzle_frozen_tfr_critical(req,1800,{},data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 std::cout<<"Tfr critical numerical checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
