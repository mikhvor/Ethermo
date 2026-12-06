#include "nozzle_frozen.hpp"
#include "command.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool ok=false;try{f();}catch(const std::runtime_error&){ok=true;}check(ok,"invalid target accepted");}
int main(){try{
 check(!frozen_throat_amounts_match_for_test(1e-25,0),"trace amount disappeared");
 check(!frozen_throat_amounts_match_for_test(1e-25,1e-24),"trace amount changed substantially");
 check(frozen_throat_amounts_match_for_test(1e-25,1e-25*(1+1e-9)),"small relative error rejected");
 const auto denorm=std::numeric_limits<double>::denorm_min();
 check(frozen_throat_amounts_match_for_test(denorm,denorm),"equal subnormal amounts rejected");
 check(!frozen_throat_amounts_match_for_test(denorm,2*denorm),"different subnormal amounts accepted");
 check(frozen_throat_bracket_for_test({2.,1.,-1.,-2.})==std::array<std::size_t,2>{1,2},"single crossing");
 check(frozen_throat_bracket_for_test({2.,0.,-1.})==std::array<std::size_t,2>{1,1},"exact grid root counted twice");
 reject([]{(void)frozen_throat_bracket_for_test({1.,-1.,1.});});
 reject([]{(void)frozen_throat_bracket_for_test({1.,std::nullopt,-1.});});
 reject([]{(void)frozen_throat_bracket_for_test({1.,2.,3.});});
 Interval interval{100,3000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};std::vector<Species> data{h};
 NozzleRequest req;req.chamber={2000,200000,{}, {"H"},false};req.chamber.element_moles[1]=1;req.minimum_K=100;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 auto result=solve_nozzle_frozen_throat_sections(req,{{FrozenThroatTargetKind::area_ratio,1},{FrozenThroatTargetKind::pressure_Pa,50000},{FrozenThroatTargetKind::area_ratio,2},{FrozenThroatTargetKind::pressure_Pa,150000}},data);
 check(result.sections.size()==4&&!result.sections[0].frozen&&result.sections[1].frozen&&result.sections[2].frozen&&result.sections[3].frozen,"section type");
 const auto& throat=result.throat.state;const auto& exit=*result.sections[1].frozen;
 bool throat_warning=false;for(const auto& warning:exit.warnings){check(warning.find("frozen at chamber equilibrium")==std::string::npos,"contradictory chamber freezing warning");if(warning.find("frozen at the equilibrium throat")!=std::string::npos)throat_warning=true;}
 check(throat_warning,"missing throat freezing warning");
 bool approximate=false;for(const auto& warning:exit.warnings)if(warning.find("approximate local estimate")!=std::string::npos)approximate=true;
 check(approximate,"missing throat pressure uncertainty warning");
 check(exit.exit.amounts[0].moles==throat.exit.tp_result.amounts[0].moles,"composition changed");
 check(std::abs(exit.exit.entropy_J_per_K-throat.chamber.properties.entropy_J_per_K)<2e-8*std::max(1.0,std::abs(throat.chamber.properties.entropy_J_per_K)),"entropy balance");
 check(std::abs(req.basis_kg*exit.velocity_m_s*exit.velocity_m_s/2-(throat.chamber.properties.enthalpy_J-exit.exit.enthalpy_J))<1e-6,"energy balance");
 check(std::abs(*result.sections[2].actual_area_ratio-2)<1e-4,"area ratio");
 check((*result.sections[2].pressure_bracket_Pa)[0]<=result.sections[2].frozen->exit.pressure_Pa && result.sections[2].frozen->exit.pressure_Pa<=(*result.sections[2].pressure_bracket_Pa)[1],"pressure bracket");
 check(result.sections[3].frozen->exit.temperature_K>throat.exit.tp_result.temperature_K,"upstream of throat temperature");
 reject([&]{solve_nozzle_frozen_throat_sections(req,{{FrozenThroatTargetKind::pressure_Pa,200001}},data);});
 reject([&]{solve_nozzle_frozen_throat_sections(req,{{FrozenThroatTargetKind::area_ratio,.9}},data);});
 reject([&]{solve_nozzle_frozen_throat_sections(req,{{FrozenThroatTargetKind::area_ratio,1.000001}},data);});
 reject([&]{solve_nozzle_frozen_throat_sections(req,{{FrozenThroatTargetKind::area_ratio,1000}},data);});
 CalculationBudget budget;budget.cancel();req.budget=&budget;bool cancelled=false;try{(void)solve_nozzle_frozen_throat_sections(req,{},data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 std::cout<<"Frozen throat numerical checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
