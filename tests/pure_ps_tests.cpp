#include "pure_ps.hpp"
#include "ion_ideal_equilibrium.hpp"
#include "nosol_data.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* message){if(!v)throw std::runtime_error(message);}
template<class F> void reject(F f,const char* message){bool bad=false;try{f();}catch(const CalculationCancelled&){throw;}catch(const std::exception&){bad=true;}check(bad,message);}
}
int main(){try{
 const auto& data=nasa_species();
 const std::vector<std::string> neutral{"K","Na","K2","Na2","KNa"};
 const std::vector<std::string> ions{"K+","Na+","K-","Na-","K2+","e-"};
 // Controlled NASA snapshot: clip liquid fits, then construct the same
 // constant-Cp continuation used by NoSol. The active liquid joins at 1300 K.
 {
  std::vector<Species> clipped;
  for(const char* name:{"K","Na","K2","Na2","KNa","K(L)","Na(L)"}) {
   auto s=find_species(data,name);if(s.condensed)s.intervals[0].minimum_K=1300;clipped.push_back(std::move(s));
  }
  ElementVector atoms{};atoms[*element_index("K")]=1;atoms[*element_index("Na")]=1;
  auto extended=make_nosol_data(atoms,1299.9,clipped).species;
  IdealTPRequest q{1300,1000000,atoms,neutral,{{"K(L)"},{"Na(L)"}},nullptr};
  const auto forward=solve_ideal_tp(q,extended);
  PSRequest r{};r.pressure_Pa=1000000;r.minimum_K=1299.9;r.maximum_K=1300.1;r.element_moles=atoms;
  r.entropy_J_per_K=forward.result.properties.entropy_J_per_K;r.candidates=neutral;r.candidates.push_back("K(L)");r.candidates.push_back("Na(L)");
  const auto answer=solve_pure_ps(r,extended);check(std::abs(answer.tp_result.temperature_K-1300)<1e-4,"NoSol join rejected");
  const auto bad_join=[&](auto mutate,const char* label){auto bad=extended;auto& k=const_cast<Species&>(find_species(bad,"K(L)"));mutate(k);reject([&]{solve_pure_ps(r,bad);},label);};
  bad_join([](Species& s){s.intervals[0].origin=IntervalOrigin::source;},"unmarked join accepted");
  bad_join([](Species& s){s.intervals[0].maximum_K-=.001;},"join gap accepted");
  bad_join([](Species& s){s.intervals[0].maximum_K+=.001;},"join overlap accepted");
  bad_join([](Species& s){s.intervals[0].coefficients[7]+=1;},"enthalpy discontinuity accepted");
  bad_join([](Species& s){s.intervals[0].coefficients[8]+=1;},"entropy discontinuity accepted");
  bad_join([](Species& s){s.intervals[0].coefficients[2]+=.1;},"Cp discontinuity accepted");
  // This perturbation preserves Cp, H, S and G exactly at the join but makes
  // Cp vary away from it; a forged constant-Cp marker must not admit it.
  bad_join([](Species& s){
   constexpr double t=1300,c=1e-4;auto& a=s.intervals[0].coefficients;
   a[2]-=c*t;a[3]+=c;a[7]+=c*t*t/2;a[8]+=c*t*std::log(t)-c*t;
  },"nonconstant Cp extension accepted");
  {
   auto extreme=extended;auto& k=const_cast<Species&>(find_species(extreme,"K(L)"));
   k.intervals[0].minimum_K=1e307;k.intervals[0].maximum_K=1e308;
   k.intervals[1].minimum_K=1e308;k.intervals[1].maximum_K=1.1e308;
   auto high=r;high.minimum_K=9e307;high.maximum_K=1.05e308;
   reject([&]{solve_pure_ps(high,extreme);},"overflowing continuity scale accepted");
  }
 }
 for(bool ion:{false,true})for(double pressure:{1000000.,2000000.}) {
  PSRequest r{};r.pressure_Pa=pressure;r.minimum_K=1299.9;r.maximum_K=1300.1;r.ionized=ion;
  r.element_moles[*element_index("K")]=1;r.element_moles[*element_index("Na")]=1;
  r.candidates=neutral;if(ion)r.candidates.insert(r.candidates.end(),ions.begin(),ions.end());
  r.candidates.push_back("K(L)");r.candidates.push_back("Na(L)");
  auto gas=neutral;if(ion)gas.insert(gas.end(),ions.begin(),ions.end());
  IdealTPRequest q{1300,pressure,r.element_moles,gas,{{"K(L)"},{"Na(L)"}},nullptr};
  auto reference=ion?solve_ion_ideal_tp(q,data):solve_ideal_tp(q,data);
  // Entropy calculated independently from individual NASA properties and
  // gas partial pressures; pure condensed phases have no mixing term.
  double n=0,s=0;for(const auto& a:reference.result.amounts)if(!a.condensed)n+=a.moles;
  for(const auto& a:reference.result.amounts)if(a.moles>0){
   auto p=nasa_properties(find_species(data,a.name),1300);
   s+=a.moles*(p.s_J_mol_K-(a.condensed?0:gas_constant*std::log((a.moles/n)*(pressure/standard_pressure))));
  }
  check(std::abs(s-reference.result.properties.entropy_J_per_K)<1e-8,"forward entropy");
  r.entropy_J_per_K=s;const auto result=solve_pure_ps(r,data);const auto& state=result.tp_result;
  check(std::abs(state.temperature_K-1300)<1e-4,"inverse temperature");
  check(std::abs(result.entropy_residual_J_per_K)<1e-7,"entropy residual");
  check(state.ionized==ion && !state.ideal_solution_model,"model identity");
  check((state.properties.ideal_gas_volume_m3>0)==(pressure==1000000.),"gas/condensed state");
  double pos=0,neg=0;ElementVector balance{};bool condensed=false;
  for(const auto& a:state.amounts){const auto& sp=find_species(data,a.name);for(size_t e=0;e<element_count;++e)balance[e]+=a.moles*sp.atoms[e];if(a.charge>0)pos+=a.moles*a.charge;else neg-=a.moles*a.charge;if(a.condensed && a.moles>0)condensed=true;check(a.solution_group==0,"solution label");}
  check(condensed,"no condensed phase");
  for(size_t e=0;e<element_count;++e)check(std::abs(balance[e]-r.element_moles[e])<1e-9,"element balance");
  if(ion && n>0)check(pos>0 && neg>0 && std::abs(pos-neg)<1e-9*std::max(pos,neg),"relative ion charge");
  if(ion && n==0)check(pos==0&&neg==0,"condensed charge");
  auto fixed=r;fixed.fixed_species={{"Na",0.1}};reject([&]{solve_pure_ps(fixed,data);},"FIX accepted");
  auto unbalanced=r;unbalanced.element_moles[*element_index("K")]=-1;reject([&]{solve_pure_ps(unbalanced,data);},"bad balance accepted");
  auto bad=r;bad.entropy_J_per_K+=1e9;reject([&]{solve_pure_ps(bad,data);},"unbracketed entropy accepted");
  bad=r;bad.minimum_K=300;bad.maximum_K=400;reject([&]{solve_pure_ps(bad,data);},"phase boundary accepted");
  bad=r;bad.candidates.push_back("Na(cr)");reject([&]{solve_pure_ps(bad,data);},"competing phase accepted");
  if(ion){bad=r;bad.candidates.erase(std::remove(bad.candidates.begin(),bad.candidates.end(),"e-"),bad.candidates.end());reject([&]{solve_pure_ps(bad,data);},"missing charge carrier accepted");}
  CalculationBudget stop;stop.cancel();bad=r;bad.budget=&stop;bool cancelled=false;try{solve_pure_ps(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation ignored");
  // N is absent and must not affect a manual candidate list.
  bad=r;bad.candidates.push_back("N2");auto filtered=solve_pure_ps(bad,data);
  check(std::none_of(filtered.tp_result.amounts.begin(),filtered.tp_result.amounts.end(),[](const Amount& a){return a.name=="N2";}),"incompatible candidate retained");
 }
 // Real source phases with a separate inert gas constrain a pure condensed
 // amount and allow an inverse entropy solve on both sides of each join.
 for(const char* solid_name:{"Al2O3(a)","C(gr)"}) {
  const auto solid=find_species(data,solid_name);
  auto atoms=solid.atoms;atoms[*element_index("Ar")]=1;
  NoSolData transformed;
  if(std::string(solid_name)=="C(gr)")transformed=make_nosol_data(solid.atoms,4900,data,{true,5100});
  else transformed=make_nosol_data(solid.atoms,2200,{solid,find_species(data,"Al2O3(L)")});
  const std::string name=std::string(solid_name)=="C(gr)"?"C(L)":"Al2O3(L)";
  const auto liquid=find_species(transformed.species,name);
  const std::vector<std::string> gases=std::string(solid_name)=="C(gr)"?
      std::vector<std::string>{"Ar","C","C2","C3"}:
      std::vector<std::string>{"Ar","Al","AlO","O","O2"};
  std::vector<Species> subset;for(const auto& gas:gases)subset.push_back(find_species(data,gas));subset.push_back(liquid);
  const double edge=liquid.intervals[0].maximum_K;
  const double pressure=name=="C(L)"?1e9:100000;
  IdealTPRequest q{edge,pressure,atoms,gases,{{name}},nullptr};
  IdealTPResult state;try {state=solve_ideal_tp(q,subset);} catch(const std::exception& e){throw std::runtime_error(std::string("real forward ")+name+": "+e.what());}
  if(!std::any_of(state.result.amounts.begin(),state.result.amounts.end(),[&](const Amount& a){return a.name==name && a.condensed && a.moles>0;}))throw std::runtime_error("real NoSol liquid inactive: "+name);
  PSRequest r{};r.pressure_Pa=pressure;r.minimum_K=edge-1;r.maximum_K=edge+1;r.element_moles=atoms;
  r.entropy_J_per_K=state.result.properties.entropy_J_per_K;r.candidates=gases;r.candidates.push_back(name);
  PSResult found;try {found=solve_pure_ps(r,subset);} catch(const std::exception& e){throw std::runtime_error(std::string("real inverse ")+name+": "+e.what());}
  check(std::abs(found.tp_result.temperature_K-edge)<.001,"real NoSol join solve");
  check(std::any_of(found.tp_result.amounts.begin(),found.tp_result.amounts.end(),[&](const Amount& a){return a.name==name && a.condensed && a.moles>0;}),"real inverse liquid inactive");
 }
 // At this saturation pressure the active phase changes inside the bracket.
 // The inverse calculation must reject it rather than interpolate across it.
 {
  const double t=1300;const auto gas=nasa_properties(find_species(data,"Na"),t),liquid=nasa_properties(find_species(data,"Na(L)"),t);
  const double p=standard_pressure*std::exp(((liquid.h_J_mol-t*liquid.s_J_mol_K)-(gas.h_J_mol-t*gas.s_J_mol_K))/(gas_constant*t));
  PSRequest r{};r.pressure_Pa=p;r.minimum_K=1299.9;r.maximum_K=1300.1;r.element_moles[*element_index("Na")]=1;r.candidates={"Na","Na(L)"};r.entropy_J_per_K=gas.s_J_mol_K;
  bool active_set=false;try{(void)solve_pure_ps(r,data);}catch(const std::exception& e){active_set=std::string(e.what()).find("changes active phases")!=std::string::npos;}
  check(active_set,"active phase transition not rejected");
 }
 std::cout<<"pure P,S checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
