#include "mx_resolver.hpp"
#include <iostream>
#include <stdexcept>
#include <algorithm>
using namespace ethermo;
namespace {
void check(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
template<class F> void reject(F f,const char* msg){try{f();}catch(const std::runtime_error&){return;}throw std::runtime_error(msg);}
void run(){
 const auto& data=nasa_species();
 const auto job=parse_dos("<Noion>P=.1,T=1300,[Na]=1,[K]=1,MX1=k*Na,k*K;");
 const auto r=resolve_dos_mixtures(job,1300,job.elements,{"Na","K","Na(L)","K(L)","KNa"},data);
 check(r.mixtures.size()==1 && r.mixtures[0].species==std::vector<std::string>{"Na(L)","K(L)"},"liquid resolution failed");
 check(r.source_to_catalog.size()==2 && r.source_to_catalog[0]==std::make_pair(std::string("k*Na"),std::string("Na(L)")),"source mapping missing");
 check(r.pure_candidates==std::vector<std::string>{"Na","K","KNa"},"pure phase not replaced");
 check(!r.warnings.empty(),"unverified miscibility warning missing");
 reject([&]{resolve_dos_mixtures(job,371.01,job.elements,{},data);},"ambiguous transition accepted");
 const auto solids=resolve_dos_mixtures(job,300,job.elements,{"Na(cr)","K(cr)"},data);
 check(solids.mixtures[0].species==std::vector<std::string>{"Na(cr)","K(cr)"},"solid solution rejected");
 reject([&]{resolve_dos_mixtures(job,340,job.elements,{},data);},"mixed liquid and solid accepted");
 const auto unknown=parse_dos("<Noion>P=.1,T=2100,[Si]=1,[O]=3,[Al]=2,MX1=k*SiO2,k*Al2O3;");
 reject([&]{resolve_dos_mixtures(unknown,2100,unknown.elements,{},data);},"unknown aggregate state accepted");
 const auto absent=parse_dos("<Noion>P=.1,T=1300,[Na]=1,[Fe]=1,[O]=1,MX1=k*Na,k*FeO;");
 const auto missing=resolve_dos_mixtures(absent,1300,absent.elements,{"Na(L)"},data);
 check(missing.mixtures.size()==1 && missing.mixtures[0].species==std::vector<std::string>{"Na(L)"},"missing component changed group");
 check(std::any_of(missing.warnings.begin(),missing.warnings.end(),[](const auto& w){return w.find("k*FeO")!=std::string::npos;}),"missing component not reported");
 const auto duplicate=parse_dos("<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,k*Si1;");
 reject([&]{resolve_dos_mixtures(duplicate,2100,duplicate.elements,{},data);},"normalized duplicate accepted");
 const auto cross=parse_dos("<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,MX2=k*Si1;");
 reject([&]{resolve_dos_mixtures(cross,2100,cross.elements,{},data);},"cross-group duplicate accepted");
 auto fixed=job;fixed.fixed_species.push_back({"k*Na",job.mixtures[0].components[0].atoms,true,1,0,false});
 reject([&]{resolve_dos_mixtures(fixed,1300,fixed.elements,{},data);},"FIX conflict accepted");
 auto excluded=job;excluded.exclusions.push_back({"k*Na",job.mixtures[0].components[0].atoms,true,0,false});
 reject([&]{resolve_dos_mixtures(excluded,1300,excluded.elements,{},data);},"DEL conflict accepted");
 for(const std::string op:{"FIX","DEL"}) {
  const auto constrained=parse_dos("<Noion>P=.1,T=1300,[Na]=1,[K]=1,MX1=k*Na,k*K,"+op+"=12*Na"+(op=="FIX"?"-.1;":";"));
  try {resolve_dos_mixtures(constrained,1300,constrained.elements,{},data);}
  catch(const std::runtime_error& e) {
   check(std::string(e.what()).find("conflicts with "+op)!=std::string::npos,"numeric phase marker misread in MX conflict");
   continue;
  }
  throw std::runtime_error("MX conflict with numeric phase marker accepted");
 }
 auto zero_coefficients=job;zero_coefficients.mixtures[0].components[0].coefficients=std::array<double,4>{0,0,0,0};
 check(resolve_dos_mixtures(zero_coefficients,1300,zero_coefficients.elements,{},data).mixtures[0].species==r.mixtures[0].species,"zero ideal coefficients rejected");
 auto nonideal=job;nonideal.mixtures[0].components[0].coefficients=std::array<double,4>{0,0,.001,0};
 reject([&]{resolve_dos_mixtures(nonideal,1300,nonideal.elements,{},data);},"nonideal coefficients ignored");
 auto no_k=job.elements;no_k[*element_index("K")]=0;
 const auto filtered=resolve_dos_mixtures(job,1300,no_k,{"Na(L)","K(L)"},data);
 check(filtered.mixtures[0].species==std::vector<std::string>{"Na(L)"},"incompatible element not filtered");
 ElementVector empty{};
 const auto no_components=resolve_dos_mixtures(job,1300,empty,{},data);
 check(no_components.mixtures.empty() && std::any_of(no_components.warnings.begin(),no_components.warnings.end(),[](const auto& w){return w.find("не осталось доступных компонентов")!=std::string::npos;}),"empty group warning misrepresents exclusion");
 const auto start=CalculationBudget::Clock::now(), deadline=start+std::chrono::seconds(1);
 unsigned checks=0;
 CalculationBudget budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 bool interrupted=false;
 try {(void)resolve_dos_mixtures(job,1300,job.elements,{"Na","K","Na(L)","K(L)"},data,&budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"MX resolution ignored deadline inside catalog scan");
 checks=0;
 CalculationBudget selection_budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 interrupted=false;
 try {(void)automatic_candidates(job.elements,1200,1400,false,data,&selection_budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"MX candidate selection ignored deadline inside catalog scan");
 checks=0;
 CalculationBudget ion_selection_budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 interrupted=false;
 try {(void)automatic_ion_candidates(job.elements,1200,1400,data,{},&ion_selection_budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"ion MX candidate selection ignored deadline inside catalog scan");
}
}
int main(){try{run();std::cout<<"MX resolver tests: PASS\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
