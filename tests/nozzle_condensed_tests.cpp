#include "nozzle_condensed.hpp"
#include "command.hpp"
#include "pure_ps_local_test_hook.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#ifndef ETHERMO_NOZZLE_CONDENSED_TESTING
#error Condensed nozzle hooks require the test-only library.
#endif
namespace ethermo::testing { void set_before_condensed_inverse(std::function<void()>); void set_after_condensed_local(std::function<void()>); }
struct ScopedInverseHook {
 explicit ScopedInverseHook(std::function<void()> f){ethermo::testing::set_before_condensed_inverse(std::move(f));}
 ~ScopedInverseHook(){ethermo::testing::set_before_condensed_inverse({});}
};
struct ScopedPostLocalHook {
 explicit ScopedPostLocalHook(std::function<void()> f){ethermo::testing::set_after_condensed_local(std::move(f));}
 ~ScopedPostLocalHook(){ethermo::testing::set_after_condensed_local({});}
};
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
template<class F> void reject(F f){bool ok=false;try{f();}catch(const std::runtime_error&){ok=true;}check(ok,"invalid nozzle request accepted");}
double mu_rt(const Result& state,const std::string& name){
 double gas=0,amount=-1;bool condensed=false;
 for(const auto& a:state.amounts){if(!a.condensed)gas+=a.moles;if(a.name==name){amount=a.moles;condensed=a.condensed;}}
 check(amount>0 && gas>0,"chemical potential unavailable");
 const double g=nasa_properties(find_species(nasa_species(),name),state.temperature_K).g_rt;
 return g+(condensed?0.0:std::log(amount/gas*state.pressure_Pa/standard_pressure));
}
void graphite_pa(bool ionized) {
 const auto& data=nasa_species();
 NozzleRequest req;
 auto& q=req.chamber;
 q.temperature_K=2200;
 q.pressure_Pa=200000;
 q.element_moles[*element_index("Ar")]=10;
 q.element_moles[*element_index("C")]=1;
 q.candidates={"C","C2","C3","Ar","C4","C5","C(gr)"};
 q.ionized=ionized;
 if(ionized)for(const auto* name:{"Ar+","C+","C-","C2+","C2-","e-"})q.candidates.push_back(name);
 req.basis_kg=*element_basis_kg(q.element_moles);
 req.exit_pressure_Pa=100000;
 req.minimum_K=1000;
 req.maximum_K=q.temperature_K;
 req.allow_local_ps_fallback=true;
 // A pressure scan without the outlet flag retains the stricter rules.
 reject([&]{solve_nozzle_pure_condensed(req,data);});
 req.exit_maximum_K=q.temperature_K;
 const auto split=solve_nozzle_pure_condensed(req,data);
 check(std::abs(split.exit.tp_result.temperature_K-1717.618596)<.001,"graphite outlet across a fit boundary");
 req.exit_maximum_K=1718;
 const auto limited=solve_nozzle_pure_condensed(req,data);
 check(limited.pure_ps_local && limited.pure_ps_local->requested_temperature_K[1]==1718 &&
       std::any_of(limited.pure_ps_local->probes.begin(),limited.pure_ps_local->probes.end(),[](const auto& p){
        return p.successful && p.solver=="ordinary_tp" && !p.primary_error.empty();
       }),"singular TP retry or solver provenance lost");
 for(const auto* section:{&split,&limited}) {
  const auto& exit=section->exit.tp_result;
  check(exit.amounts.size()==q.candidates.size() && std::abs(exit.temperature_K-split.exit.tp_result.temperature_K)<.0001 &&
        std::abs(exit.properties.entropy_J_per_K-section->chamber.properties.entropy_J_per_K)<1e-6,
        "graphite PA composition, bounds or entropy");
  check(std::any_of(exit.amounts.begin(),exit.amounts.end(),[](const auto& a){return a.name=="C(gr)" && a.moles>.999;}),
        "graphite phase lost");
  check(std::any_of(section->warnings.begin(),section->warnings.end(),[](const auto& w){return w.find("PA. После singular")!=w.npos;}) &&
        std::any_of(section->warnings.begin(),section->warnings.end(),[](const auto& w){return w.find("Между пробами")!=w.npos;}),
        "PA retry or sampling warning missing");
 }
 req.exit_maximum_K=1717;
 reject([&]{solve_nozzle_pure_condensed(req,data);});
 req.exit_maximum_K=1718;
 // A small entropy overlap inside the allowed fit tolerance gives
 // distinct roots on the two sides. Report both without rounding to 2000.
 auto overlap=data;
 for(auto& row:overlap)if(row.name=="C(gr)")row.intervals.at(1).coefficients[8]+=4.5e-8;
 auto near=req;
 near.exit_pressure_Pa=153097.43868;
 near.exit_maximum_K=q.temperature_K;
 bool ambiguous=false;
 try{(void)solve_nozzle_pure_condensed(near,overlap);}
 catch(const NozzleTemperatureAmbiguity& e) {
  const std::string message=e.what();
  ambiguous=message.find("1999.999")!=message.npos && message.find("2000.000")!=message.npos;
 }
 check(ambiguous,"both PA roots should be printed at full precision");
 // The join is above the outlet search but lies on the actual path.
 for(int coefficient:{7,8}) {
  auto bad=data;
  for(auto& row:bad)if(row.name=="C(gr)")row.intervals.at(1).coefficients[coefficient]+=1.;
  reject([&]{solve_nozzle_pure_condensed(req,bad);});
 }
 if(ionized)return;
 // At 600 K only the pinned NASA graphite data may defer the individual
 // fit check to the equilibrium mixture. A manual exit bound below the
 // join must not remove it from the path between the inlet and the exit.
 auto cold=req;
 cold.chamber.temperature_K=cold.maximum_K=2000;
 cold.chamber.pressure_Pa=100000;
 cold.exit_pressure_Pa=2000;
 cold.minimum_K=300;
 cold.exit_maximum_K=550;
 const auto crossing=solve_nozzle_pure_condensed(cold,data);
 check(std::abs(crossing.exit.tp_result.temperature_K-482.317507)<.001 &&
       std::abs(crossing.exit.entropy_residual_J_per_K)<1e-6 &&
       std::any_of(crossing.warnings.begin(),crossing.warnings.end(),[](const auto& w){
        return w.find("стыка C(gr) при 600 К")!=w.npos;
       }),"600 K graphite mixture check or exit temperature missing");
 auto altered=data;
 for(auto& row:altered)if(row.name=="C(gr)")row.intervals.front().coefficients[7]+=1.;
 reject([&]{solve_nozzle_pure_condensed(cold,altered);});
 cold.exit_maximum_K.reset();
 reject([&]{solve_nozzle_pure_condensed(cold,data);});
 // Dilute H is gaseous at both endpoints. A test solid with
 // p_sat(2000 K) = 151 Pa becomes active only between those endpoints.
 std::vector<Species> fixture;
 for(const auto& name:q.candidates)fixture.push_back(find_species(data,name));
 auto hydrogen=find_species(data,"H");
 hydrogen.intervals={{1000,3000,{0,0,10,0,0,0,0,0,0}}};
 fixture.push_back(hydrogen);
 hydrogen.name="H(s)";
 hydrogen.condensed=true;
 hydrogen.intervals[0].coefficients={0,0,2,0,0,0,0,10400,
    -8*(1-std::log(2000.))+10400./2000-std::log(151./standard_pressure)};
 fixture.push_back(hydrogen);
 q.element_moles[*element_index("H")]=.01;
 q.candidates.push_back("H");
 q.candidates.push_back("H(s)");
 req.basis_kg=*element_basis_kg(q.element_moles);
 req.minimum_K=1700;
 req.exit_maximum_K=1740;
 bool changed=false;
 try{(void)solve_nozzle_pure_condensed(req,fixture);}
 catch(const std::runtime_error& e){changed=std::string(e.what()).find("меняются активные фазы")!=std::string::npos;}
 check(changed,"PA skipped an intermediate active phase above the outlet bracket");
}
int main(){try{
 graphite_pa(false);
 graphite_pa(true);
 NozzleRequest req;req.chamber.temperature_K=1010;req.chamber.pressure_Pa=100000;
 req.chamber.element_moles[*element_index("K")]=1;req.chamber.element_moles[*element_index("Na")]=1;
 req.chamber.candidates={"K","Na","K2","Na2","KNa","K(L)","Na(L)"};
 req.exit_pressure_Pa=99000;req.minimum_K=1008.9;req.maximum_K=1010.1;
 req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 const auto result=solve_nozzle_pure_condensed(req,nasa_species());
 check(std::abs(result.exit.tp_result.temperature_K-1009.0152659)<.001,"temperature");
 check(std::abs((result.chamber.properties.enthalpy_J-result.exit.tp_result.properties.enthalpy_J)-103.5)<.2,"enthalpy drop");
 check(std::abs(result.exit.entropy_residual_J_per_K)<.00001,"entropy");
 check(std::abs(result.velocity_m_s*result.velocity_m_s*req.basis_kg/2-(result.chamber.properties.enthalpy_J-result.exit.tp_result.properties.enthalpy_J))<1e-8,"energy");
 check(std::abs(result.mass_flux_kg_m2_s*result.specific_area_m2_s_kg-1)<1e-12,"flux");
 bool liquid=false;for(const auto& a:result.exit.tp_result.amounts)if(a.name=="Na(L)"&&a.moles>.6)liquid=true;check(liquid,"liquid phase missing");
 check(result.chamber.gas_only_condensed_volume_ignored && result.exit.tp_result.gas_only_condensed_volume_ignored,"missing condensed-volume marker");
 {
  ScopedInverseHook hook([]{throw TPSingularError("test singular");});
  bool strict=false;try{(void)solve_nozzle_pure_condensed(req,nasa_species());}catch(const TPSingularError&){strict=true;}
  check(strict,"strict pressure scan used local fallback");
  auto enabled=req;enabled.allow_local_ps_fallback=true;
  const auto local=solve_nozzle_pure_condensed(enabled,nasa_species());
  check(local.pure_ps_local && local.pure_ps_local->probes.size()==17,"local trace missing");
  check(std::abs(local.exit.tp_result.temperature_K-result.exit.tp_result.temperature_K)<.001,"local result differs");
 }
 {
  ScopedInverseHook hook([]{throw std::runtime_error("test structural error");});
  auto enabled=req;enabled.allow_local_ps_fallback=true;bool propagated=false;
  try{(void)solve_nozzle_pure_condensed(enabled,nasa_species());}catch(const std::runtime_error& e){propagated=std::string(e.what())=="test structural error";}
  check(propagated,"non-singular error was masked");
 }
 {
  ScopedInverseHook hook([]{throw TPSingularError("test singular");});
  testing::ScopedPurePSLocalProbe local_hook([](double,Result*){throw TPSingularError("probe singular");});
  auto enabled=req;enabled.allow_local_ps_fallback=true;bool retained=false;
  try{(void)solve_nozzle_pure_condensed(enabled,nasa_species());}
  catch(const PurePSLocalFailure& e){retained=e.probes.size()==17 && !e.probes.front().successful && e.probes.front().error=="probe singular";}
  check(retained,"failed local trace was lost");
 }
 {
  ScopedInverseHook hook([]{throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
  auto enabled=req;enabled.allow_local_ps_fallback=true;bool cancelled=false;
  try{(void)solve_nozzle_pure_condensed(enabled,nasa_species());}catch(const CalculationCancelled&){cancelled=true;}
  check(cancelled,"cancellation was masked");
 }
 {
  ScopedInverseHook hook([]{throw TPSingularError("test singular");});
  ScopedPostLocalHook post([]{throw std::runtime_error("post-local verification failure");});
  auto enabled=req;enabled.allow_local_ps_fallback=true;bool retained=false;
  try{(void)solve_nozzle_pure_condensed(enabled,nasa_species());}
  catch(const NozzlePostLocalFailure& e){
   bool nested=false;try{std::rethrow_if_nested(e);}catch(const std::runtime_error& x){nested=std::string(x.what())=="post-local verification failure";}
   retained=nested && e.trace.probes.size()==17;
  }
  check(retained,"post-local failure or nested cause was lost");
 }
 check(!result.warnings.empty()&&result.warnings[0].find("condensed volume")!=std::string::npos,"missing volume warning");
 auto ionic=req;ionic.chamber.ionized=true;ionic.chamber.pressure_Pa=1000000;ionic.chamber.temperature_K=1300;
 ionic.exit_pressure_Pa=999000;ionic.minimum_K=1298.9;ionic.maximum_K=1300.1;
 for(const auto* name:{"K+","Na+","K-","Na-","K2+","e-"})ionic.chamber.candidates.push_back(name);
 const auto plasma=solve_nozzle_pure_condensed(ionic,nasa_species());
 // Independent Cantera/VCS equilibrium and entropy root, same NASA9 data.
 check(std::abs(plasma.exit.tp_result.temperature_K-1299.8406336155)<.001,"Cantera ionized temperature");
 check(std::abs((plasma.chamber.properties.enthalpy_J-plasma.exit.tp_result.properties.enthalpy_J)-14.6747478)<.03,"Cantera ionized enthalpy drop");
 double positive=0,negative=0;bool plasma_condensed=false;
 for(const auto& a:plasma.exit.tp_result.amounts){if(a.charge>0)positive+=a.moles*a.charge;if(a.charge<0)negative-=a.moles*a.charge;if(a.condensed&&a.moles>0)plasma_condensed=true;if(a.name=="Na(L)")check(std::abs(a.moles-.3640952477)<.0001,"Cantera ionized condensed amount");if(a.name=="K+")check(std::abs(a.moles-5.944563e-9)<1e-9,"Cantera ionized potassium amount");}
 check(plasma_condensed&&positive>0&&negative>0&&std::abs(positive-negative)<1e-9*std::max(positive,negative),"ionized condensed charge");
 for(const auto* state:{&plasma.chamber,&plasma.exit.tp_result}){
  check(std::abs(mu_rt(*state,"Na")-mu_rt(*state,"Na(L)"))<1e-7,"active liquid/gas chemical potential");
  check(std::abs(mu_rt(*state,"K")-mu_rt(*state,"K+")-mu_rt(*state,"e-"))<1e-7,"ionization chemical potential");
 }
 auto bad=req;bad.exit_pressure_Pa=100000;reject([&]{solve_nozzle_pure_condensed(bad,nasa_species());});
 bad=req;bad.basis_kg*=2;reject([&]{solve_nozzle_pure_condensed(bad,nasa_species());});
 bad=req;bad.chamber.fixed_species={{"Na",.1}};reject([&]{solve_nozzle_pure_condensed(bad,nasa_species());});
 bad=req;bad.minimum_K=1009.9;reject([&]{solve_nozzle_pure_condensed(bad,nasa_species());});
 bad=req;bad.chamber.candidates={"Na(L)"};bad.chamber.element_moles={};bad.chamber.element_moles[*element_index("Na")]=1;bad.basis_kg=*element_basis_kg(bad.chamber.element_moles);reject([&]{solve_nozzle_pure_condensed(bad,nasa_species());});
 auto invalid_data=nasa_species();for(auto& species:invalid_data)if(species.name=="Na(L)")species.charge=1;
 reject([&]{solve_nozzle_pure_condensed(req,invalid_data);});
 CalculationBudget budget;budget.cancel();bad=req;bad.budget=&budget;bool cancelled=false;try{solve_nozzle_pure_condensed(bad,nasa_species());}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 std::cout<<"Pure condensed nozzle tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
