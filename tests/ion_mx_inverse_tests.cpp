#include "ion_mx_inverse.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
void check(bool x,const char* s){if(!x)throw std::runtime_error(s);}
int main(){try{
 const auto& d=nasa_species();
 const std::vector<std::string> gas={"K","Na","K2","Na2","KNa","K+","Na+","K-","Na-","K2+","e-"};
 const std::vector<std::vector<std::string>> groups={{"K(L)","Na(L)"}};
 const std::vector<unsigned> ids={1};
 IonMXInverseRequest q;q.minimum_K=1299;q.maximum_K=1301;q.element_moles[*element_index("K")]=1;q.element_moles[*element_index("Na")]=1;q.candidates=gas;q.candidates.insert(q.candidates.end(),groups[0].begin(),groups[0].end());
 for(double p:{450000.,1000000.}) {
  q.pressure_Pa=p;
  auto eval=[&](double t){IdealTPRequest x{t,p,q.element_moles,gas,groups,q.budget};auto result=solve_ion_ideal_tp(x,d);result.result.ideal_solution_model=true;for(size_t i=0;i<result.phase_indices.size();++i)if(result.phase_indices[i])result.result.amounts[i].solution_group=1;return result;};
  for(auto property:{IonMXProperty::enthalpy,IonMXProperty::entropy}) {
   q.target=property==IonMXProperty::enthalpy?(p==450000?193366.13503137842:65615.90811986718):(p==450000?329.71710168758165:230.77689860004745);
   auto r=solve_ion_mx_inverse(q,property,d,gas,groups,ids,eval,100);
   check(std::abs(r.tp_result.temperature_K-1300)<.0001,"reference inverse temperature");
   check(std::abs(r.residual)<r.scale*1e-10,"reference inverse residual");
   check((r.tp_result.properties.ideal_gas_volume_m3>0)==(p==450000),"gas phase state");
  }
  q.target=1e20;bool refused=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::enthalpy,d,gas,groups,ids,eval,100);}catch(const std::exception&){refused=true;}check(refused,"unreachable accepted");
  q.target=p==450000?329.71710168758165:230.77689860004745;
  for(int mutation=0;mutation<8;++mutation){
   auto bad=[&](double t){auto r=eval(t);switch(mutation){case 0:r.result.properties.entropy_J_per_K+=1;break;case 1:r.result.properties.enthalpy_J+=100;break;case 2:r.result.amounts[0].moles+=1;break;case 3:r.result.amounts.back().solution_group=2;break;case 4:r.phase_indices.back()=0;break;case 5:r.result.properties.ideal_gas_volume_m3+=1;break;case 6:r.result.charge_residual_mol=1;break;case 7:r.result.max_kkt_residual=1;break;}return r;};
   refused=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::entropy,d,gas,groups,ids,bad,100);}catch(const std::exception&){refused=true;}check(refused,"corrupt callback accepted");
  }
  if(p==450000){auto bad=[&](double t){auto r=eval(t);for(auto& a:r.result.amounts)if(a.name=="e-")a.moles*=2;return r;};refused=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::entropy,d,gas,groups,ids,bad,100);}catch(const std::exception&){refused=true;}check(refused,"charge imbalance accepted");}
  {auto missing=gas;missing.pop_back();bool rejected=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::entropy,d,missing,groups,ids,eval,100);}catch(const std::exception&){rejected=true;}check(rejected,"missing electron accepted");}
  {auto damaged=d;for(auto& species:damaged)if(species.name=="K")species.intervals.clear();bool rejected=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::entropy,damaged,gas,groups,ids,eval,100);}catch(const std::exception&){rejected=true;}check(rejected,"missing NASA intervals accepted");}
  {auto saved=q.target;q.target=(p==450000?193366.13503137842:65615.90811986718)+1;bool rejected=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::enthalpy,d,gas,groups,ids,eval,0);}catch(const std::exception&){rejected=true;}q.target=saved;check(rejected,"iteration limit ignored");}
  CalculationBudget budget;budget.cancel();q.budget=&budget;bool cancelled=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::entropy,d,gas,groups,ids,eval,100);}catch(const CalculationCancelled&){cancelled=true;}q.budget=nullptr;check(cancelled,"cancellation ignored");
 }
 q.pressure_Pa=450000;q.minimum_K=1200;q.maximum_K=1450;q.target=193366.13503137842;
 auto transition=[&](double t){IdealTPRequest x{t,q.pressure_Pa,q.element_moles,gas,groups,q.budget};auto result=solve_ion_ideal_tp(x,d);result.result.ideal_solution_model=true;for(size_t i=0;i<result.phase_indices.size();++i)if(result.phase_indices[i])result.result.amounts[i].solution_group=1;return result;};
 bool boundary_refused=false;try{(void)solve_ion_mx_inverse(q,IonMXProperty::enthalpy,d,gas,groups,ids,transition,100);}catch(const std::exception& e){boundary_refused=std::string(e.what()).find("changes active phases")!=std::string::npos;}check(boundary_refused,"phase transition accepted or failed for another reason");
 // Analytical NASA9 model: C <=> C+ + e-. The very small ionization
 // contributes less than one ulp to H and S, so the independent targets are
 // H=3.5 R T and S=3.5 R log(T) at standard pressure.
 {
  Interval neutral{800,1200,{}};neutral.coefficients[2]=3.5;
  Interval ion=neutral;ion.coefficients[8]=-710;
  for(bool bas:{false,true}){
   auto lower=ion,upper=ion;lower.maximum_K=upper.minimum_K=1000;upper.coefficients[7]=100;
   Species cation{"Cion",{1},false,{lower,upper},false,0,bas?"local_astra_bas_unverified":"",1};
   auto discontinuous=[&](double lo,double hi){
    try{validate_ion_mx_species_range(cation,lo,hi);}
    catch(const std::runtime_error& e){
     if(std::string(e.what()).find("Discontinuous Ion MX inverse")==0)return true;
     throw;
    }
    return false;
   };
   check(discontinuous(900,1000)==!bas,"Ion MX enthalpy jump at upper bound");
   check(discontinuous(1000,1100)==bas,"Ion MX enthalpy jump at lower bound");
   check(discontinuous(900,std::nextafter(1000.,1100.)),"Ion MX enthalpy jump inside bracket");
  }
  std::vector<Species> synthetic{
   {"Cgas",{1,0,0,0},false,{neutral},false,0,"",0},
   {"Cion",{1,0,0,0},false,{ion},false,0,"",1},
   {"e-",{},false,{neutral},false,0,"",-1}};
  const std::vector<std::string> trace_gas={"Cgas","Cion","e-"};
  const std::vector<std::vector<std::string>> no_groups;
  const std::vector<unsigned> no_ids;
  IonMXInverseRequest trace;trace.pressure_Pa=standard_pressure;
  trace.minimum_K=900;trace.maximum_K=1100;trace.element_moles[0]=1;trace.candidates=trace_gas;
  auto eval=[&](double t){IdealTPRequest x{t,trace.pressure_Pa,trace.element_moles,trace_gas,no_groups,trace.budget};return solve_ion_ideal_tp(x,synthetic);};
  for(auto property:{IonMXProperty::enthalpy,IonMXProperty::entropy}){
   constexpr double expected_temperature=1037;
   trace.target=property==IonMXProperty::enthalpy?3.5*gas_constant*expected_temperature:3.5*gas_constant*std::log(expected_temperature);
   const auto result=solve_ion_mx_inverse(trace,property,synthetic,trace_gas,no_groups,no_ids,eval,100);
   check(std::abs(result.tp_result.temperature_K-expected_temperature)<1e-5,"trace inverse temperature");
   double positive=0,negative=0;
   for(const auto& a:result.tp_result.amounts){if(a.charge>0)positive+=a.moles*a.charge;else negative-=a.moles*a.charge;}
   check(positive>1e-151 && positive<1e-148 && negative>0,"trace charge is not about 1e-150");
   check(std::abs(positive-negative)<=1e-9*std::max(positive,negative),"trace relative charge balance");
   auto broken=[&](double t){auto r=eval(t);for(auto& a:r.result.amounts)if(a.name=="e-")a.moles*=2;return r;};
   bool rejected=false;
   try{(void)solve_ion_mx_inverse(trace,property,synthetic,trace_gas,no_groups,no_ids,broken,100);}
   catch(const std::exception& e){rejected=std::string(e.what()).find("charge balance failed")!=std::string::npos;}
   check(rejected,"trace charge imbalance accepted");

   // With a larger ionization energy both carriers fall below binary64.
   // Their logarithms follow from C <=> C+ + e- at standard pressure.
   auto cold=synthetic;
   cold[1].intervals[0].coefficients[8]=-1600;
   const auto logged=[&](double t){
    IdealTPResult x{};
    x.phase_indices={0,0,0};
    auto& v=x.result;
    v.temperature_K=t;v.pressure_Pa=standard_pressure;v.ionized=true;
    const double log_n=.5*(3.5*(std::log(t)-1)-1600);
    v.amounts={{"Cgas",false,1},{"Cion",false,0,1,0,true,log_n},{"e-",false,0,-1,0,true,log_n}};
    v.properties.ideal_gas_volume_m3=gas_constant*t/standard_pressure;
    v.properties.enthalpy_J=3.5*gas_constant*t;
    v.properties.entropy_J_per_K=3.5*gas_constant*std::log(t);
    return x;
   };
   const auto reject=[&](auto damage,const char* message){
    const auto bad=[&](double t){auto x=logged(t);damage(x.result);return x;};
    try{(void)solve_ion_mx_inverse(trace,property,cold,trace_gas,no_groups,no_ids,bad,100);}
    catch(const std::runtime_error&){return;}
    throw std::runtime_error(message);
   };
   reject([](Result&){},"ion traces accepted without permission");
   trace.allow_negligible_traces=true;
   const auto solved=solve_ion_mx_inverse(trace,property,cold,trace_gas,no_groups,no_ids,logged,100);
   check(std::abs(solved.tp_result.temperature_K-expected_temperature)<1e-5 &&
         solved.tp_result.amounts[1].trace && solved.tp_result.amounts[2].trace,"logarithmic ion pair lost");
   reject([](Result& v){v.amounts[2].log_trace_moles+=1e-5;},"unbalanced logarithmic ion pair");
   reject([](Result& v){v.amounts[2].trace=false;},"unmarked zero electron");
   reject([](Result& v){v.amounts[1].trace=v.amounts[2].trace=false;},"two unmarked zeros");
   reject([](Result& v){v.charge_residual_mol=1e-30;},"forged charge residual for traces");
   reject([](Result& v){v.amounts[1].log_trace_moles=v.amounts[2].log_trace_moles=-100;},"representable ion pair marked as traces");
   reject([](Result& v){v.amounts[2].log_trace_moles=std::numeric_limits<double>::quiet_NaN();},"nonfinite electron trace");
   reject([](Result& v){v.amounts[0].trace=true;},"positive gas marked as trace");
   // A gas trace can be negligible compared to a mole of carrier gas
   // while accounting for a large fraction of the charged particles.
   auto mixed=cold;
   mixed.push_back(cold[1]);
   mixed.back().name="Cion2";
   auto gas=trace_gas;gas.push_back("Cion2");
   auto input=trace;input.candidates=gas;
   const auto mixed_probe=[&](double t){
    auto x=logged(t);
    x.phase_indices.push_back(0);
    x.result.amounts[1]={"Cion",false,1e-307,1};
    x.result.amounts[2]={"e-",false,1e-307,-1};
    x.result.amounts.push_back({"Cion2",false,0,1,0,true,-709.});
    return x;
   };
   rejected=false;
   try{(void)solve_ion_mx_inverse(input,property,mixed,gas,no_groups,no_ids,mixed_probe,100);}
   catch(const std::runtime_error& e){rejected=std::string(e.what()).find("trace charge contribution")!=std::string::npos;}
   check(rejected,"material share of charge hidden by a gas trace");
   trace.allow_negligible_traces=false;
  }
 }
 std::cout<<"ion MX inverse: PASS\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
