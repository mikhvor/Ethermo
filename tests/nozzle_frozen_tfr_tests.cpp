#include "nozzle_frozen.hpp"
#include "command.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
void check(bool x,const char* s){if(!x)throw std::runtime_error(s);}
template<class F> void reject(F f){bool ok=false;try{f();}catch(const std::runtime_error&){ok=true;}check(ok,"invalid Tfr accepted");}
int main(){try{
 Interval interval{500,3000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};std::vector<Species> data{h};
 NozzleRequest req;req.chamber={2000,200000,{}, {"H"},false};req.chamber.element_moles[1]=1;req.minimum_K=500;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 const double target=1600,expected=200000*std::pow(target/2000,2.5);
 auto r=solve_nozzle_frozen_temperature(req,target,{150000,50000},data);
 check(r.freeze_point&&r.pressure_bracket_Pa&&r.sections.size()==2,"freeze point missing");
 check(std::abs(r.freeze_point->state.pressure_Pa/expected-1)<1e-5,"freeze pressure");
 check(r.sections[0].equilibrium&&!r.sections[0].frozen&&r.sections[1].frozen&&!r.sections[1].equilibrium,"section types");
 const auto& f=*r.sections[1].frozen;
 check(std::abs(f.exit.temperature_K-2000*std::pow(.25,.4))<1e-3,"frozen temperature");
 check(std::abs(f.entropy_residual_J_per_K)<1e-8,"entropy");
 check(std::abs(f.velocity_m_s*f.velocity_m_s*req.basis_kg/2-(f.chamber.properties.enthalpy_J-f.exit.enthalpy_J))<1e-6,"energy");
 check(f.exit.amounts[0].moles==r.freeze_point->state.amounts[0].moles,"composition");
 auto above=solve_nozzle_frozen_temperature(req,2100,{100000},data);check(!above.freeze_point&&above.sections[0].equilibrium,"unreached above chamber");
 auto below=solve_nozzle_frozen_temperature(req,1000,{150000},data);check(!below.freeze_point&&below.sections[0].equilibrium,"unreached below exits");
 auto chamber=solve_nozzle_frozen_temperature(req,2000,{100000},data);check(!chamber.freeze_point&&chamber.sections[0].frozen,"freeze in chamber");
 auto zero=solve_nozzle_frozen_temperature(req,0,{100000},data);check(zero.sections[0].frozen.has_value(),"Tfr=0 chamber freeze");
 auto solid=h;solid.name="H(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-8250;solid.intervals[0].coefficients[8]=-5;
 auto phase_req=req;phase_req.chamber.candidates.push_back("H(s)");auto phase_data=data;phase_data.push_back(solid);auto phase_exit=phase_req;phase_exit.exit_pressure_Pa=100000;
 reject([&]{(void)solve_nozzle(phase_exit,phase_data);});
 auto phase_frozen=solve_nozzle_frozen_temperature(phase_req,0,{100000},phase_data);check(phase_frozen.sections[0].frozen.has_value(),"Tfr=0 incorrectly required equilibrium exit");
 auto intermediate=solve_nozzle_frozen_temperature(phase_req,1950,{100000},phase_data);
 check(intermediate.freeze_point&&intermediate.sections[0].frozen.has_value(),"Tfr crossing incorrectly required equilibrium after freeze");
 auto close_solid=solid;
 const double phase_t=1949.;
 close_solid.intervals[0].coefficients[7]=phase_t*std::log(2*std::pow(phase_t/2000,2.5))-5*phase_t;
 auto close_data=data;close_data.push_back(close_solid);
 auto close_phase=solve_nozzle_frozen_temperature(phase_req,1950,{100000},close_data);
 check(close_phase.freeze_point&&close_phase.sections[0].frozen.has_value(),"phase boundary near Tfr caused false rejection");
 const double exact_pressure=200000*std::pow(1600./2000,2.5);
 bool incorrectly_frozen=false;
 try {auto exact=solve_nozzle_frozen_temperature(req,1600,{exact_pressure},data);
      incorrectly_frozen=!exact.sections[0].equilibrium.has_value()||exact.sections[0].frozen.has_value();}
 catch(const std::runtime_error&){/* a boundary unresolved at finite precision is an explicit refusal */}
 check(!incorrectly_frozen,"boundary incorrectly frozen");
 auto wide=h;wide.intervals[0].minimum_K=30;auto wide_req=req;wide_req.minimum_K=30;
 auto deep=solve_nozzle_frozen_temperature(wide_req,1600,{100},std::vector<Species>{wide});
 check(deep.freeze_point&&deep.sections[0].frozen.has_value(),"adaptive scan missed freeze corridor");
 auto close=solve_nozzle_frozen_temperature(req,1999.9,{100000},data);
 const double close_p=200000*std::pow(1999.9/2000.,2.5);
 check(close.freeze_point&&close.pressure_bracket_Pa&&close.sections[0].frozen,"near-chamber freeze missing");
 check(std::abs(close.freeze_point->state.pressure_Pa/close_p-1)<1e-8,"near-chamber TP pressure incorrect");
 check(std::abs(close.freeze_point->entropy_residual_J_per_K)<1e-8,"near-chamber TP entropy residual");
 frozen_tfr_exit_temperature_guard_for_test(2000.,1999.9);
 reject([]{frozen_tfr_exit_temperature_guard_for_test(1999.8,1999.9);});
 reject([]{frozen_tfr_exit_temperature_guard_for_test(std::numeric_limits<double>::quiet_NaN(),1999.9);});
 auto gap=h;auto gap_low=interval,gap_high=interval;gap_low.maximum_K=1999.93;gap_high.minimum_K=1999.97;gap.intervals={gap_low,gap_high};
 reject([&]{(void)solve_nozzle_frozen_temperature(req,1999.9,{100000},std::vector<Species>{gap});});
 auto jump=h;auto jump_low=interval,jump_high=interval;jump_low.maximum_K=1999.95;jump_high.minimum_K=1999.95;jump_high.coefficients[8]=.001;jump.intervals={jump_low,jump_high};
 reject([&]{(void)solve_nozzle_frozen_temperature(req,1999.9,{100000},std::vector<Species>{jump});});
 jump_high.coefficients[8]=0;jump.intervals={jump_low,jump_high};
 auto continuous_near=solve_nozzle_frozen_temperature(req,1999.9,{100000},std::vector<Species>{jump});
 check(continuous_near.freeze_point.has_value(),"continuous near-chamber NASA interval rejected");
 auto near_solid=solid;const double near_phase_t=1999.95;
 near_solid.intervals[0].coefficients[7]=near_phase_t*std::log(2*std::pow(near_phase_t/2000,2.5))-5*near_phase_t;
 auto near_phase_data=data;near_phase_data.push_back(near_solid);
 reject([&]{(void)solve_nozzle_frozen_temperature(phase_req,1999.9,{100000},near_phase_data);});
 auto adaptive=frozen_temperature_scan_for_test(10,5,{0},[](double x){if(x<4.8)throw std::runtime_error("too cold");return x-5;});
 check(adaptive&&(*adaptive)[0]==5,"adaptive scan did not bracket successful point");
 reject([]{(void)frozen_temperature_scan_for_test(10,5,{7.5,0},[](double x){if(x<8)throw std::runtime_error("internal gap");return x-5;});});
 reject([&]{(void)solve_nozzle_frozen_temperature(req,-1,{100000},data);});
 reject([&]{(void)solve_nozzle_frozen_temperature(req,1600,{200000},data);});
 CalculationBudget budget;budget.cancel();req.budget=&budget;bool cancelled=false;try{(void)solve_nozzle_frozen_temperature(req,1600,{100000},data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 std::cout<<"Frozen temperature tests passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
