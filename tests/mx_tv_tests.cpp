#include "mx_tv.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
int main(){try{
 const auto& data=nasa_species();
 IdealTPRequest tp;tp.temperature_K=1300;tp.pressure_Pa=450000;
 tp.element_moles[*element_index("K")]=1;tp.element_moles[*element_index("Na")]=1;
 tp.gas_species={"K","Na","K2","Na2","KNa"};tp.condensed_groups={{"K(L)","Na(L)"}};
 const auto original=solve_ideal_tp(tp,data);
 IdealTVRequest tv;tv.temperature_K=tp.temperature_K;tv.volume_m3=original.result.properties.ideal_gas_volume_m3;
 tv.element_moles=tp.element_moles;tv.gas_species=tp.gas_species;tv.condensed_groups=tp.condensed_groups;
 auto result=solve_ideal_tv(tv,data);
 check(std::abs(result.result.pressure_Pa/tp.pressure_Pa-1)<1e-8,"pressure recovery");
 check(result.phase_indices==original.phase_indices,"phase identities");
 for(size_t i=0;i<result.result.amounts.size();++i)
  check(std::abs(result.result.amounts[i].moles-original.result.amounts[i].moles)<1e-8,"amount recovery");
 check(std::abs(result.result.properties.ideal_gas_volume_m3/tv.volume_m3-1)<1e-10,"volume recovery");
 // Single ideal gas has the exact equation of state and no condensed phases.
 std::vector<Species> synthetic{{"Cgas",{1,0,0,0},false,{},true,0,""}};
 IdealTVRequest gas;gas.temperature_K=1000;gas.volume_m3=.1;gas.element_moles={2,0,0,0};gas.gas_species={"Cgas"};
 auto analytical=solve_ideal_tv(gas,synthetic);
 check(std::abs(analytical.result.pressure_Pa/(2*gas_constant*1000/.1)-1)<1e-9,"ideal gas EOS");
 check(analytical.result.amounts[0].moles==2,"ideal gas balance");
 // A mixed phase competes with an additional high-energy pure phase.
 std::vector<Species> phases{{"Cgas",{1,0,0,0},false,{},true,5,""},{"Ngas",{0,0,0,1},false,{},true,0,""},
  {"Cmix",{1,0,0,0},true,{},true,0,""},{"Nmix",{0,0,0,1},true,{},true,2,""},{"Cpure",{1,0,0,0},true,{},true,50,""}};
 IdealTPRequest pt;pt.temperature_K=1000;pt.pressure_Pa=100000;pt.element_moles={1,0,0,1};pt.gas_species={"Cgas","Ngas"};pt.condensed_groups={{"Cmix","Nmix"},{"Cpure"}};
 const auto reference=solve_ideal_tp(pt,phases);
 IdealTVRequest vt;vt.temperature_K=pt.temperature_K;vt.volume_m3=reference.result.properties.ideal_gas_volume_m3;vt.element_moles=pt.element_moles;vt.gas_species=pt.gas_species;vt.condensed_groups=pt.condensed_groups;
 const auto competing=solve_ideal_tv(vt,phases);
 check(competing.phase_indices==std::vector<size_t>({0,0,1,1,2}),"mixed and pure identities");
 check(competing.result.amounts.back().moles==0,"unstable pure phase active");
 check(std::abs(competing.result.pressure_Pa/pt.pressure_Pa-1)<1e-9,"mixed phase pressure");
 auto bad=tv;bad.volume_m3=0;bool rejected=false;try{(void)solve_ideal_tv(bad,data);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"zero volume accepted");
 bad=tv;bad.gas_species.clear();rejected=false;try{(void)solve_ideal_tv(bad,data);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"no gas candidates accepted");
 CalculationBudget cancelled;cancelled.cancel();bad=tv;bad.budget=&cancelled;rejected=false;try{(void)solve_ideal_tv(bad,data);}catch(const CalculationCancelled&){rejected=true;}check(rejected,"cancellation ignored");
 size_t calls=0;const auto start=CalculationBudget::Clock::now();CalculationBudget deadline(start+std::chrono::seconds(1),[&]{return ++calls>20?start+std::chrono::seconds(2):start;});bad=tv;bad.budget=&deadline;
 rejected=false;try{(void)solve_ideal_tv(bad,data);}catch(const CalculationCancelled& e){rejected=e.reason()==CalculationCancelled::Reason::deadline;}check(rejected && calls>20,"deadline ignored");
 std::cout<<"MX V,T tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
