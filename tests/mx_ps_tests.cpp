#include "mx_ps.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool x,const char* m){if(!x)throw std::runtime_error(m);}
int main(int argc,char** argv){try{
 // At a shared endpoint ASTRA.BAS selects the lower fit, NASA the upper.
 for(bool bas:{false,true}){
  Interval lower{1000,1200,{}};lower.coefficients[2]=3.5;
  auto upper=lower;upper.minimum_K=1200;upper.maximum_K=1500;upper.coefficients[8]=1;
  Species carbon{"C(c)",{1},true,{lower,upper},false,0,bas?"local_astra_bas_unverified":""};
  auto discontinuous=[&](double lo,double hi){
   try{validate_mx_ps_species_range(carbon,lo,hi);}
   catch(const std::runtime_error& e){
    if(std::string(e.what()).find("Discontinuous MX P,S")==0)return true;
    throw;
   }
   return false;
  };
  check(discontinuous(1199.9,1200)==!bas,"MX P,S entropy jump at upper bound");
  check(discontinuous(1200,1200.1)==bas,"MX P,S entropy jump at lower bound");
  check(discontinuous(std::nextafter(1200.,0.),1200.1),"MX P,S entropy jump inside bracket");
 }
 const auto& data=nasa_species();
 const std::vector<std::string> gas{"K","Na","K2","Na2","KNa"};
 const std::vector<std::vector<std::string>> groups{{"K(L)","Na(L)"}};
 const std::vector<unsigned> ids{1};
 PSRequest r{};r.pressure_Pa=450000;r.minimum_K=1299.9;r.maximum_K=1300.1;r.candidates=gas;r.candidates.insert(r.candidates.end(),groups[0].begin(),groups[0].end());r.element_moles[*element_index("K")]=1;r.element_moles[*element_index("Na")]=1;
 auto evaluate=[&](double t){IdealTPRequest q{t,r.pressure_Pa,r.element_moles,gas,groups,r.budget};auto out=solve_ideal_tp(q,data);out.result.ideal_solution_model=true;for(size_t i=0;i<out.phase_indices.size();++i)if(out.phase_indices[i])out.result.amounts[i].solution_group=1;return out;};
 auto target=evaluate(1300);r.entropy_J_per_K=argc>1?std::stod(argv[1]):target.result.properties.entropy_J_per_K;
 auto solved=solve_mx_ps_with_evaluator(r,data,gas,groups,ids,evaluate,100);
 check(std::abs(solved.tp_result.temperature_K-1300)<1e-3,"MX P,S temperature");
 check(std::abs(solved.entropy_residual_J_per_K)<1e-6,"MX P,S residual");
 if(argc>1)std::cout<<"RESULT "<<json(solved.tp_result)<<'\n';
 {
  // A second K gas with the same H and 800 R less entropy has a
  // negligible amount. Its reported logarithm must still be checked.
  auto extra=find_species(data,"K");
  extra.name="Ktrace";
  for(auto& fit:extra.intervals)fit.coefficients[8]-=800;
  auto catalog=data;catalog.push_back(extra);
  auto gases=gas;gases.push_back(extra.name);
  auto q=r;q.candidates.push_back(extra.name);
  const auto probe=[&](double t){
   auto v=evaluate(t);
   const double log_n=std::log(v.result.amounts[0].moles)-800;
   v.result.amounts.insert(v.result.amounts.begin()+gas.size(),Amount{extra.name,false,0,0,0,true,log_n});
   v.phase_indices.insert(v.phase_indices.begin()+gas.size(),0);
   return v;
  };
  const auto reject=[&](auto damage,const char* message){
   auto bad=[&](double t){auto v=probe(t);damage(v.result.amounts);return v;};
   try{(void)solve_mx_ps_with_evaluator(q,catalog,gases,groups,ids,bad,100);}
   catch(const std::runtime_error&){return;}
   throw std::runtime_error(message);
  };
  reject([](auto&){},"MX P,S accepted a trace without permission");
  q.allow_negligible_traces=true;
  const auto found=solve_mx_ps_with_evaluator(q,catalog,gases,groups,ids,probe,100);
  check(found.tp_result.temperature_K==solved.tp_result.temperature_K &&
        found.tp_result.amounts[gas.size()].trace,"MX P,S lost a trace");
  reject([&](auto& a){a[gas.size()].log_trace_moles=-100;},"MX P,S accepted representable trace");
  reject([&](auto& a){a[gas.size()].moles=1e-50;},"MX P,S accepted positive trace");
  reject([](auto& a){a.back().trace=true;},"MX P,S accepted condensed trace");
 }
 r.pressure_Pa=1000000;target=evaluate(1300);r.entropy_J_per_K=argc>2?std::stod(argv[2]):target.result.properties.entropy_J_per_K;
 const auto liquid=solve_mx_ps_with_evaluator(r,data,gas,groups,ids,evaluate,100);
 check(liquid.tp_result.properties.ideal_gas_volume_m3==0,"MX P,S fully condensed");
 if(argc>2)std::cout<<"RESULT "<<json(liquid.tp_result)<<'\n';
 bool rejected=false;try{auto bad=[&](double t){auto v=evaluate(t);v.result.properties.entropy_J_per_K+=100;return v;};(void)solve_mx_ps_with_evaluator(r,data,gas,groups,ids,bad,100);}catch(const std::runtime_error&){rejected=true;}check(rejected,"forged entropy accepted");
 rejected=false;try{auto bad=r;bad.entropy_J_per_K+=1e6;(void)solve_mx_ps_with_evaluator(bad,data,gas,groups,ids,evaluate,100);}catch(const std::runtime_error&){rejected=true;}check(rejected,"unbracketed entropy accepted");
 rejected=false;try{auto bad=r;bad.minimum_K=300;bad.maximum_K=500;(void)solve_mx_ps_with_evaluator(bad,data,gas,groups,ids,evaluate,100);}catch(const std::runtime_error&){rejected=true;}check(rejected,"phase data boundary accepted");
 rejected=false;try{auto bad=r;bad.element_moles[*element_index("K")]=0;(void)solve_mx_ps_with_evaluator(bad,data,gas,groups,ids,evaluate,100);}catch(const std::runtime_error&){rejected=true;}check(rejected,"incompatible composition accepted");
 rejected=false;try{auto bad=[&](double t){auto v=evaluate(t);if(t>1300)v.result.properties.entropy_J_per_K+=1000;return v;};(void)solve_mx_ps_with_evaluator(r,data,gas,groups,ids,bad,100);}catch(const std::runtime_error&){rejected=true;}check(rejected,"entropy discontinuity accepted");
 CalculationBudget budget;budget.cancel();r.budget=&budget;bool cancelled=false;try{(void)solve_mx_ps_with_evaluator(r,data,gas,groups,ids,evaluate,100);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation ignored");
 CalculationBudget deadline(CalculationBudget::Clock::now()-std::chrono::seconds(1));r.budget=&deadline;bool timed_out=false;try{(void)solve_mx_ps_with_evaluator(r,data,gas,groups,ids,evaluate,100);}catch(const CalculationCancelled& e){timed_out=e.reason()==CalculationCancelled::Reason::deadline;}check(timed_out,"deadline ignored");
 std::cout<<"MX P,S checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
