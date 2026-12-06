#include "empirical_mx_inverse.hpp"
#include "dos_parser.hpp"
#include "empirical_mx_inverse_test_hook.hpp"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace ethermo;
namespace {
void require(bool v,const char* s){if(!v)throw std::runtime_error(s);}
EmpiricalMXRequest base(double t){auto job=parse_dos("<Noion>V=.01,T=1200,(100%K68.1Na31.9);");EmpiricalMXRequest x;
 x.temperature_K=t;x.volume_m3=.01;x.element_moles=job.elements;x.gas_species={"K","Na","K2","Na2","KNa"};
 x.solution_species={"K(L)","Na(L)"};x.coefficients={{{.262,.000878,0,0},{1.414,.001125,0,0}}};return x;}
}
int main(int argc,char** argv){const char* stage="startup";try{const auto& data=nasa_species();
 if(argc==2 && std::string(argv[1])=="fixture"){
  auto x=base(1200);const auto value=solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::internal_energy,914461.906345,1100,1300,nullptr},data);
  std::cout<<std::setprecision(17)<<"{\"temperature_K\":"<<value.state.temperature_K<<",\"pressure_Pa\":"<<value.state.pressure_Pa<<",\"enthalpy_J\":"<<value.state.estimated_hs->enthalpy_J<<",\"entropy_J_per_K\":"<<value.state.estimated_hs->entropy_J_per_K<<",\"residual\":"<<value.residual<<",\"amounts\":{";
  for(size_t i=0;i<value.state.amounts.size();++i){if(i)std::cout<<',';std::cout<<'"'<<value.state.amounts[i].name<<"\":"<<value.state.amounts[i].moles;}std::cout<<"}}\n";return 0;}
 for(auto property:{EmpiricalMXInverseProperty::enthalpy,EmpiricalMXInverseProperty::internal_energy,EmpiricalMXInverseProperty::entropy}){
  for(bool volume:{false,true}){if(!volume&&property==EmpiricalMXInverseProperty::internal_energy)continue;
   auto q=base(1200);if(!volume){const auto tv=solve_empirical_mx(q,data);q.volume_m3.reset();q.pressure_Pa=tv.pressure_Pa;}
   const auto forward=solve_empirical_mx(q,data);require(bool(forward.estimated_hs),"forward H/S missing");
   const double target=property==EmpiricalMXInverseProperty::enthalpy?forward.estimated_hs->enthalpy_J:
       property==EmpiricalMXInverseProperty::entropy?forward.estimated_hs->entropy_J_per_K:
       forward.estimated_hs->enthalpy_J-forward.pressure_Pa*forward.gas_volume_m3;
   stage=volume?"volume inverse":"pressure inverse";
   // A fixed P obtained at 1200 K need not admit a mixed solution over the
   // full experimental range. Keep the pressure test inside that branch.
   const double minimum=volume?1000.:1199.99, maximum=volume?4000.:1200.01;
   const auto result=solve_empirical_mx_inverse({q,property,target,minimum,maximum,nullptr},data);
   require(std::abs(result.state.temperature_K-1200)<.01,"inverse temperature");
   require(std::abs(result.residual)<=1e-8*result.scale,"inverse residual");
   require(result.searched_temperature_K[0]==(volume?1100.:minimum) && result.searched_temperature_K[1]==(volume?1300.:maximum) && result.requested_temperature_K[1]==maximum,"search provenance");
   require(result.state.estimated_hs.has_value(),"inverse H/S missing");
  }
 }
 for(double temperature:{1100.,1300.}){auto x=base(temperature);const auto forward=solve_empirical_mx(x,data);
  const double target=forward.estimated_hs->enthalpy_J-forward.pressure_Pa*forward.gas_volume_m3;
  auto inverse=solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::internal_energy,target,1100,1300,nullptr},data);
  require(std::abs(inverse.state.temperature_K-temperature)<.01,"endpoint inverse root");}
 {auto x=base(1150);x.coefficients={{{.2,.002,.2,.0002},{.1,.001,.1,.0001}}};
  auto forward=solve_empirical_mx(x,data);auto inverse=solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,forward.estimated_hs->entropy_J_per_K,1100,1300,nullptr},data);
  require(std::abs(inverse.state.temperature_K-1150)<.01,"inverse c,d coefficients");}
 {auto x=base(1200);const auto forward=solve_empirical_mx(x,data);const double target=forward.estimated_hs->entropy_J_per_K;
  EmpiricalMXInverseTrace trace;
  {testing::ScopedEmpiricalInverseHook hook([](size_t i,double&,bool& available,std::vector<std::string>&){if(i==4)available=false;});bool rejected=false;
   try{(void)solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,target,1100,1300,nullptr,&trace},data);}catch(const std::runtime_error&){rejected=true;}
   require(rejected && trace.probes[4].status==EmpiricalMXInverseProbeStatus::unavailable,"inverse bridged a missing temperature");}
  {testing::ScopedEmpiricalInverseHook hook([](size_t i,double& f,bool&,std::vector<std::string>&){f=i%2?1e6:-1e6;});bool rejected=false;
   try{(void)solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,target,1100,1300,nullptr,&trace},data);}catch(const std::runtime_error& e){rejected=std::string(e.what()).find("multiple")!=std::string::npos;}
   require(rejected,"multiple sampled brackets accepted");}
  {testing::ScopedEmpiricalInverseHook hook([](size_t i,double& f,bool&,std::vector<std::string>& phases){f=i<4?-1e6:1e6;if(i>=4)phases.push_back("changed");});bool rejected=false;
   try{(void)solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,target,1100,1300,nullptr,&trace},data);}catch(const std::runtime_error&){rejected=true;}
   require(rejected,"phase boundary bridged");}
  {testing::ScopedEmpiricalInverseHook hook([](size_t i,double&,bool&,std::vector<std::string>&){if(i==1)throw std::logic_error("forced structural failure");});bool rejected=false;
   try{(void)solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,target,1100,1300,nullptr,&trace},data);}catch(const std::logic_error& e){rejected=std::string(e.what())=="forced structural failure";}
   require(rejected && trace.probes[1].status==EmpiricalMXInverseProbeStatus::fatal && trace.probes[2].status==EmpiricalMXInverseProbeStatus::unstarted,"structural failure or trace lost");}
  {testing::ScopedEmpiricalInverseHook hook([](size_t i,double&,bool&,std::vector<std::string>&){if(i==1)throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});bool stopped=false;
   try{(void)solve_empirical_mx_inverse({x,EmpiricalMXInverseProperty::entropy,target,1100,1300,nullptr,&trace},data);}catch(const CalculationCancelled&){stopped=true;}
   require(stopped && trace.probes[1].status==EmpiricalMXInverseProbeStatus::cancelled && trace.probes[2].status==EmpiricalMXInverseProbeStatus::unstarted,"cancel trace lost");}}
 auto q=base(1200);bool rejected=false;try{(void)solve_empirical_mx_inverse({q,EmpiricalMXInverseProperty::entropy,1e99,1100,1300,nullptr},data);}catch(const std::runtime_error&){rejected=true;}require(rejected,"unbracketed inverse accepted");
 rejected=false;try{(void)solve_empirical_mx_inverse({q,static_cast<EmpiricalMXInverseProperty>(99),0,1100,1300,nullptr},data);}catch(const std::invalid_argument&){rejected=true;}require(rejected,"invalid inverse property accepted");
 {auto extended=data;auto omitted=find_species(data,"K(L)");omitted.name="K(deliberately-omitted)";omitted.intervals.front().minimum_K=1150;extended.push_back(omitted);
  const auto forward=solve_empirical_mx(q,data);auto inverse=solve_empirical_mx_inverse({q,EmpiricalMXInverseProperty::entropy,forward.estimated_hs->entropy_J_per_K,1100,1300,nullptr},extended);
  require(std::abs(inverse.state.temperature_K-1200)<.01,"unselected condensed phase must not change caller-selected model");}
 rejected=false;try{(void)solve_empirical_mx_inverse({q,EmpiricalMXInverseProperty::enthalpy,0,300,1000,nullptr},data);}catch(const std::runtime_error&){rejected=true;}require(rejected,"outside interval accepted");
 CalculationBudget budget;budget.cancel();bool stopped=false;try{(void)solve_empirical_mx_inverse({q,EmpiricalMXInverseProperty::entropy,0,1100,1300,&budget},data);}catch(const CalculationCancelled&){stopped=true;}require(stopped,"cancel swallowed");
 std::cout<<"Empirical MX inverse numerical checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<stage<<": "<<e.what()<<'\n';return 1;}}
