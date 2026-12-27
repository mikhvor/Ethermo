#include "mx_tv.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
void binary_carrier_test(const std::vector<Species>& data) {
 IdealTPRequest tp;
 tp.element_moles[*element_index("K")]=20;
 tp.element_moles[*element_index("Na")]=10;
 tp.element_moles[*element_index("Ar")]=.25;
 tp.gas_species={"Ar","K","Na","K2","Na2","KNa"};
 tp.condensed_groups={{"K(L)","Na(L)"}};
 bool gas_only=false,liquid=false;
 for(double t:{1100.,1200.,1300.})for(double pressure:{70000.,450000.,900000.}) {
  tp.temperature_K=t;
  tp.pressure_Pa=pressure;
  const auto reference=solve_ideal_tp(tp,data);
  const auto volume=reference.result.properties.ideal_gas_volume_m3;
  const auto solved=solve_ideal_tv({t,volume,tp.element_moles,tp.gas_species,tp.condensed_groups},data);
  const auto& state=solved.result;
  check(std::abs(state.pressure_Pa/pressure-1)<1e-8 &&
        std::abs(state.properties.ideal_gas_volume_m3/volume-1)<1e-10,"carrier volume or pressure mismatch");
  check(state.max_kkt_residual<1e-8 && reference.phase_indices==solved.phase_indices &&
        reference.result.amounts.size()==state.amounts.size(),"carrier equilibrium");
  for(size_t i=0;i<state.amounts.size();++i)
   check(std::abs(state.amounts[i].moles-reference.result.amounts[i].moles)<1e-8,"carrier composition");
  gas_only|=state.amounts.back().moles==0;
  liquid|=state.amounts.back().moles>0;
 }
 check(liquid && gas_only,"carrier test needs both phase sets");
}
void ion_volume_test(const std::vector<Species>& data) {
 IdealTPRequest tp;
 tp.temperature_K=1300;
 tp.element_moles[*element_index("K")]=1;
 tp.element_moles[*element_index("Na")]=1;
 tp.gas_species={"K","Na","K2","Na2","KNa","K+","Na+","K-","Na-","K2+","e-"};
 tp.condensed_groups={{"K(L)","Na(L)"}};
 IdealTVRequest tv{tp.temperature_K,0,tp.element_moles,tp.gas_species,tp.condensed_groups};
 // Search on either side of the starting pressure, with and without liquid.
 for(double pressure:{70000.,450000.}) {
  tp.pressure_Pa=pressure;
  const auto reference=solve_ion_ideal_tp(tp,data);
  tv.volume_m3=reference.result.properties.ideal_gas_volume_m3;
  const auto solved=solve_ion_ideal_tv(tv,data);
  const auto& state=solved.result;
  check(state.ionized && state.max_kkt_residual<1e-8 && std::abs(state.pressure_Pa/pressure-1)<1e-8,
        "ion MX pressure recovery");
  check(solved.phase_indices==reference.phase_indices && state.amounts.size()==reference.result.amounts.size(),
        "ion MX phase identities");
  double positive=0,negative=0,gas=0,liquid=0;
  for(size_t i=0;i<state.amounts.size();++i) {
   const auto& a=state.amounts[i];
   const auto& expected=reference.result.amounts[i];
   check(a.name==expected.name && a.charge==expected.charge && a.condensed==expected.condensed &&
         (expected.moles==0 ? a.moles==0 : std::abs(a.moles/expected.moles-1)<1e-7),"ion MX amount recovery");
   if(a.condensed)liquid+=a.moles;else gas+=a.moles;
   if(a.charge>0)positive+=a.charge*a.moles;else negative-=a.charge*a.moles;
  }
  check(positive>0 && std::abs(negative/positive-1)<1e-9,"ion MX charge balance");
  check(pressure==450000 ? std::abs(liquid-.36401612)<1e-6 : liquid==0,"ion MX solution stability");
  check(std::abs(state.properties.ideal_gas_volume_m3/tv.volume_m3-1)<1e-10 &&
        std::abs(gas*gas_constant*tv.temperature_K/(tv.volume_m3*state.pressure_Pa)-1)<1e-10,
        "ion MX gas volume and pressure");
 }
 bool rejected=false;
 try{(void)detail::solve_ion_pure_tv(tv,data);}catch(const std::invalid_argument&){rejected=true;}
 check(rejected,"pure ion V,T accepted an MX group");
 auto bad=tv;bad.gas_species.pop_back();rejected=false;
 try{(void)solve_ion_ideal_tv(bad,data);}catch(const std::invalid_argument&){rejected=true;}
 check(rejected,"ion MX V,T accepted a gas without electrons");
 auto charged=data;
 for(auto& sp:charged)if(sp.name=="K(L)")sp.charge=1;
 rejected=false;
 try{(void)solve_ion_ideal_tv(tv,charged);}catch(const std::invalid_argument&){rejected=true;}
 check(rejected,"ion MX V,T accepted a charged condensate");
 CalculationBudget budget;budget.cancel();tv.budget=&budget;rejected=false;
 try{(void)solve_ion_ideal_tv(tv,data);}catch(const CalculationCancelled&){rejected=true;}
 check(rejected,"ion MX V,T ignored cancellation");
}
void molecular_volume_test() {
 // Two monatomic vapours over an ideal solution of dimers. Both limits
 // of the pressure search can miss the gas volume at this small V.
 const std::vector<Species> phases{
  {"A",{1,0,0,0},false,{},true,5,""},{"B",{0,0,0,1},false,{},true,0,""},
  {"A2(c)",{2,0,0,0},true,{},true,0,""},{"B2(c)",{0,0,0,2},true,{},true,2,""}};
 IdealTVRequest tv{1000,1e-7,{1,0,0,1},{"A","B"},{{"A2(c)","B2(c)"}}};
 for(bool reverse:{false,true}) {
  if(reverse)std::swap(tv.condensed_groups[0][0],tv.condensed_groups[0][1]);
  const auto solved=solve_ideal_tv(tv,phases);
  const auto& state=solved.result;
  const auto& a=state.amounts;
  check(a.size()==4 && solved.phase_indices==std::vector<size_t>{0,0,1,1},"molecular phase mapping");
  const auto ga=a[0].moles,gb=a[1].moles,la=a[reverse?3:2].moles,lb=a[reverse?2:3].moles;
  check(ga>0 && gb>0 && la>0 && lb>0 && std::abs(ga+2*la-1)<1e-9 &&
        std::abs(gb+2*lb-1)<1e-9,"molecular element balances");
  const double scale=gas_constant*tv.temperature_K/(tv.volume_m3*standard_pressure);
  check(std::abs(2*(5+std::log(ga*scale))-std::log(la/(la+lb)))<1e-9 &&
        std::abs(2*std::log(gb*scale)-2-std::log(lb/(la+lb)))<1e-9,"molecular chemical potentials");
  check(std::abs(state.properties.ideal_gas_volume_m3/tv.volume_m3-1)<1e-10 &&
        std::abs((ga+gb)*scale*standard_pressure/state.pressure_Pa-1)<1e-10 &&
        state.max_kkt_residual<=1e-9,"molecular pressure verification");
 }
}
void ternary_volume_test() {
 // At zero potentials a gas, an ideal ternary solution and pure D coexist
 // at half the standard pressure. Changing V moves material between them.
 for(bool ion:{false,true}) {
  const double a=ion?.20:.25,d=ion?.45:.50;
  std::vector<Species> phases{
   {"A",{1},false,{},true,-std::log(.5*a),""},{"B",{0,1},false,{},true,-std::log(.075),""},
   {"C",{0,0,1},false,{},true,-std::log(.05),""},{"D",{0,0,0,1},false,{},true,-std::log(.5*d),""},
   {"A+",{1},false,{},true,-std::log(.025),"",1},{"e-",{},false,{},true,-std::log(.025),"",-1},
   {"A(c)",{1},true,{},true,-std::log(.5),""},{"B(c)",{0,1},true,{},true,-std::log(.3),""},
   {"C(c)",{0,0,1},true,{},true,-std::log(.2),""},{"D(c)",{0,0,0,1},true,{},true,0,""}};
  IdealTPRequest q{1000,.5*standard_pressure,{1.1,.66,.44,1.2},{"A","B","C","D"},
                   {{"A(c)","B(c)","C(c)"},{"D(c)"}}};
  if(ion)q.gas_species.insert(q.gas_species.end(),{"A+","e-"});
  const auto amounts=[&](double gas) {
   std::vector<Amount> v{{"A",false,a*gas},{"B",false,.15*gas},{"C",false,.1*gas},{"D",false,d*gas}};
   if(ion)v.insert(v.end(),{{"A+",false,.05*gas,1},{"e-",false,.05*gas,-1}});
   v.insert(v.end(),{{"A(c)",true,1.1-.25*gas},{"B(c)",true,.66-.15*gas},
                     {"C(c)",true,.44-.1*gas},{"D(c)",true,1.2-d*gas}});
   return v;
  };
  Result seed{};
  seed.temperature_K=q.temperature_K;seed.pressure_Pa=q.pressure_Pa;
  seed.input_element_moles=q.element_moles;seed.ionized=ion;seed.amounts=amounts(.4);
  const double volume=.1*gas_constant*q.temperature_K/q.pressure_Pa;
  const auto state=ion ? detail::retry_ion_ideal_tv(q,phases,volume,seed) :
                         detail::retry_ideal_tv(q,phases,volume,seed);
  const auto expected=amounts(.1);
  check(state.result.amounts.size()==expected.size() && state.result.max_kkt_residual<1e-9 &&
        std::abs(state.result.pressure_Pa/q.pressure_Pa-1)<1e-10 &&
        std::abs(state.result.properties.ideal_gas_volume_m3/volume-1)<1e-10,"ternary saturation at fixed volume");
  for(size_t i=0;i<expected.size();++i)
   check(state.result.amounts[i].name==expected[i].name &&
         std::abs(state.result.amounts[i].moles/expected[i].moles-1)<1e-9,"ternary solution did not re-equilibrate");
 }
}
void saturated_solid_volume_test() {
 // With zero element and charge potentials, gas partial pressures are
 // P0*exp(-g/RT). The solid activities are 3/4 and 1/4 at the same potentials.
 const std::vector<Species> phases{
  {"A",{1},false,{},true,32,""},{"B",{0,1},false,{},true,38,""},
  {"AB",{1,1},false,{},true,22,""},{"A+",{1},false,{},true,34,"",1},
  {"e-",{},false,{},true,34,"",-1},
  {"A(cr)",{1},true,{},true,-std::log(.75),""},
  {"AB2(cr)",{1,2},true,{},true,-std::log(.25),""}};
 for(bool ion:{false,true})for(bool reverse:{false,true}) {
  IdealTVRequest tv{1000,.01,{},{"A","B","AB"},{{"A(cr)","AB2(cr)"}}};
  if(ion)tv.gas_species.insert(tv.gas_species.end(),{"A+","e-"});
  if(reverse)std::swap(tv.condensed_groups[0][0],tv.condensed_groups[0][1]);
  const double scale=tv.volume_m3*standard_pressure/(gas_constant*tv.temperature_K);
  const double a=scale*std::exp(-32.),b=scale*std::exp(-38.),ab=scale*std::exp(-22.);
  const double charged=ion ? scale*std::exp(-34.) : 0.;
  // 1.5 mol of A(cr) and 0.5 mol of AB2(cr), plus the saturated gas.
  tv.element_moles={2+a+ab+charged,1+b+ab};
  const auto solved=ion ? solve_ion_ideal_tv(tv,phases) : solve_ideal_tv(tv,phases);
  const auto& state=solved.result;
  const auto count=tv.gas_species.size();
  check(state.ionized==ion && state.amounts.size()==count+2 && solved.phase_indices.size()==count+2,
        "saturated solid phase count");
  const double expected[]={a,b,ab,charged,charged};
  double gas=0;
  for(size_t i=0;i<count;++i) {
   const auto& x=state.amounts[i];
   check(x.name==tv.gas_species[i] && !x.condensed && solved.phase_indices[i]==0 &&
         std::abs(x.moles/expected[i]-1)<1e-9,"saturated solid vapor amount");
   gas+=x.moles;
  }
  for(size_t i=0;i<2;++i) {
   const auto& x=state.amounts[count+i];
   check(x.name==tv.condensed_groups[0][i] && x.condensed && solved.phase_indices[count+i]==1 &&
         std::abs(x.moles/(x.name=="A(cr)" ? 1.5 : .5)-1)<1e-9,"saturated solid component");
  }
  if(ion)check(state.amounts[3].charge==1 && state.amounts[4].charge==-1 &&
               std::abs(state.amounts[3].moles/state.amounts[4].moles-1)<1e-9 &&
               std::abs(state.charge_residual_mol/charged)<1e-9,"saturated solid charge");
  const double pressure=standard_pressure*(a+b+ab+2*charged)/scale;
  check(std::abs(state.pressure_Pa/pressure-1)<1e-9 &&
        std::abs(state.properties.ideal_gas_volume_m3/tv.volume_m3-1)<1e-10 &&
        std::abs(gas*gas_constant*tv.temperature_K/(tv.volume_m3*state.pressure_Pa)-1)<1e-10 &&
        state.max_kkt_residual<=1e-9,"saturated solid pressure or equilibrium");
 }
}
void paired_volume_test() {
 // At zero potentials, the first liquid has ratio 3:1 and the second
 // has ratio 1:4. Their coexisting vapour is fixed by the gas volume.
 const std::vector<Species> phases{
  {"A",{1},false,{},true,2,""},{"B",{0,1},false,{},true,3,""},
  {"X",{0,0,1},false,{},true,5,""},{"A+",{1},false,{},true,4,"",1},
  {"e-",{},false,{},true,4,"",-1},
  {"A(c)",{1},true,{},true,-std::log(.75),""},{"B(c)",{0,1},true,{},true,-std::log(.25),""},
  {"AX(c)",{1,0,1},true,{},true,-std::log(.2),""},{"BX(c)",{0,1,1},true,{},true,-std::log(.8),""}};
 for(bool ion:{false,true})for(bool reverse:{false,true})for(double volume:{1e-8,.1}){
  IdealTVRequest tv{1100,volume,{},{"A","B","X"},{{"A(c)","B(c)"},{"AX(c)","BX(c)"}}};
  if(ion)tv.gas_species.insert(tv.gas_species.end(),{"A+","e-"});
  if(reverse){
   std::swap(tv.condensed_groups[0],tv.condensed_groups[1]);
   std::swap(tv.condensed_groups[0][0],tv.condensed_groups[0][1]);
  }
  const double k=volume*standard_pressure/(gas_constant*tv.temperature_K);
  const double a=k*std::exp(-2.),b=k*std::exp(-3.),x=k*std::exp(-5.),q=ion?k*std::exp(-4.):0;
  tv.element_moles={4+a+q,5+b,5+x};
  const auto solved=ion?solve_ion_ideal_tv(tv,phases):solve_ideal_tv(tv,phases);
  const auto& state=solved.result;
  const double expected[]={a,b,x,q,q};
  for(size_t i=0;i<tv.gas_species.size();++i)
   check(std::abs(state.amounts.at(i).moles/expected[i]-1)<1e-9,"paired vapour balance");
  for(size_t i=0;i<4;++i){
   const auto at=tv.gas_species.size()+i;
   const auto& component=state.amounts.at(at);
   const double target=component.name=="A(c)"?3:component.name=="BX(c)"?4:1;
   check(component.name==tv.condensed_groups[i/2][i%2] && solved.phase_indices.at(at)==1+i/2 &&
         std::abs(component.moles-target)<1e-9,"paired solution identity or amount");
  }
  check(std::abs(state.pressure_Pa*k/(standard_pressure*(a+b+x+2*q))-1)<1e-9 &&
        std::abs(state.properties.ideal_gas_volume_m3/volume-1)<1e-10 &&
        state.max_kkt_residual<1e-9,"paired pressure or KKT");
 }
}
int main(){try{
 paired_volume_test();
 ternary_volume_test();
 saturated_solid_volume_test();
 molecular_volume_test();
 const auto& data=nasa_species();
 binary_carrier_test(data);
 ion_volume_test(data);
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
