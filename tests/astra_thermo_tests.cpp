#include "astra_thermo.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* why){if(!v)throw std::runtime_error(why);}
void rejects(const std::function<void()>& f,const std::string& reason){try{f();}catch(const std::exception& e){if(std::string(e.what()).find(reason)!=std::string::npos)return;throw;}throw std::runtime_error("expected rejection: "+reason);}
bool close(double a,double b){return std::abs(a-b)<=1e-10*std::max(1.,std::abs(b));}
}
int main(){try{
 const std::string source="<Noion<Inbibl>P=.101325,T=1000,[H]=2;\nH,300,6000,40,5,0,0,0,0,0,0;\nH2,300,6000,60,7,0,0,0,0,0,2000;\nENDEND";
 auto job=parse_dos(source);check(job.astra_user_database && job.astra_user_species && job.source==source,"snapshot/source missing");
 check(job.astra_user_species->size()==2,"wrong snapshot size");
 const auto& h=find_species(*job.astra_user_species,"H");const auto& h2=find_species(*job.astra_user_species,"H2");
 auto p=nasa_properties(h,1000);check(close(p.h_J_mol,5000*4.184),"H enthalpy");
 check(close(p.cp_J_mol_K,5*4.184),"H heat capacity");
 check(close(p.s_J_mol_K,(40+5*std::log(.1)+5)*4.184+gas_constant*std::log(101325./100000.)),"H entropy and pressure correction");
 p=nasa_properties(h2,1000);check(close(p.h_J_mol,9000*4.184),"H2 enthalpy");
 const auto be=parse_astra_thermo_records("Be,298,4000,44.746,4.873,.000012,-.003,1.13,-2.617,2.74,31064;ENDEND");
 p=nasa_properties(be[0],298.15);check(std::abs(p.h_J_mol/4.184-32547.)<3,"Be enthalpy");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,0,0;");},"ENDEND");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,0,0;H,6000,9000,40,5,0,0,0,0,0,0;ENDEND");},"duplicate");
 rejects([]{parse_astra_thermo_records("H,300,6000,NaN,5,0,0,0,0,0,0;ENDEND");},"numeric");
 for(const auto* sign:{"+-1","++1","--1"}) {
  const std::string row=std::string("H,300,6000,40,")+sign+",0,0,0,0,0,0;ENDEND";
  rejects([&]{parse_astra_thermo_records(row);},"numeric");
 }
 check(parse_astra_thermo_records("H,+300,+6000,40,+5,0,0,0,0,0,-1;ENDEND").size()==1,"valid signed numbers");
 // Some C++ libraries reject subnormal input at parsing; where supported,
 // verify that a representable f7 cannot disappear in NASA conversion.
 {const std::string tiny="1e-313";double value{};const auto r=std::from_chars(tiny.data(),tiny.data()+tiny.size(),value,std::chars_format::general);
  if(r.ec==std::errc{} && r.ptr==tiny.data()+tiny.size() && value!=0)
   rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,1e-313,0;ENDEND");},"underflow");}
 rejects([]{parse_astra_thermo_records("H,300,6000,1e-20,0,0,0,0,0,0,0;ENDEND");},"contribution");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,1e-300,0,0,0,1e300;ENDEND");},"contribution");
 rejects([]{parse_astra_thermo_records("H,0,6000,40,5,0,0,0,0,0,0;ENDEND");},"interval");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,0,0;ENDEND garbage");},"ENDEND");
 rejects([]{parse_dos("<Inbibl>P=.1,T=1000,[H]=2;H,300,6000,40,5,0,0,0,0,0,0;ENDEND");},"Noion");
 rejects([]{parse_dos("<Noion<Inbibl>P=.1,T=1000,1500,[H]=2;H,300,6000,40,5,0,0,0,0,0,0;ENDEND");},"single");
 rejects([]{parse_dos("<Noion<Inbibl>P=.1,T=7000,[H]=2;H,300,6000,40,5,0,0,0,0,0,0;ENDEND");},"outside");
 auto bad=*job.astra_user_species;bad[0].charge=1;rejects([&]{validate_astra_user_species(bad);},"unsupported");
 bad=*job.astra_user_species;bad[0].atoms[0]=1;rejects([&]{validate_astra_user_species(bad);},"disagree");
 const std::string record="H2,300,1200,60,7,0,0,0,0,0,2000;";
 for(const char* temperature:{"300","1200","1201"}) {
  const auto text=std::string("<Noion<Incomp>P=.101325,T=")+temperature+",[H]=2;"+record+"END";
  const auto overlay=parse_dos(text);
  check(overlay.astra_overlay_database&&!overlay.astra_user_database && overlay.astra_user_species && overlay.astra_user_species->size()==1 && overlay.source==text,"Incomp snapshot");
  validate_astra_overlay(*overlay.astra_user_species);
 }
 rejects([&]{parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+record+"ENDEND");},"expected END");
 rejects([&]{parse_dos("<Noion<Inbibl>P=.1,T=1000,[H]=2;"+record+"END");},"ENDEND");
 rejects([&]{parse_dos("<Noion<Incomp<Inbibl>P=.1,T=1000,[H]=2;"+record+"END");},"invalid document");
 rejects([&]{parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+record+record+"END");},"duplicate");
 const auto lowercase=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;h2,300,1200,60,7,0,0,0,0,0,2000;END");
 check(lowercase.astra_user_species->front().name=="h2" && resolve_astra_overlay_species(lowercase.astra_user_species->front()).name=="H2","Incomp lowercase resolution");
 rejects([]{parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;H2,300,1200,60,7,0,0,0,0,0,2000;h2,300,1200,60,7,0,0,0,0,0,2000;END");},"duplicate");
 rejects([]{parse_dos("<Noion<Incomp>P=.1,T=1000,[C]=1,[O]=1;CO,300,1200,60,7,0,0,0,0,0,2000;END");},"Unknown");
 rejects([]{parse_dos("<Noion<Incomp>P=.1,T=1000,[N]=1,[O]=1;NO,300,1200,60,7,0,0,0,0,0,2000;END");},"Atomic mass unavailable for No");
 rejects([]{parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;H3,300,1200,60,7,0,0,0,0,0,2000;END");},"Unknown");
 rejects([&]{parse_dos("<Incomp>P=.1,T=1000,[H]=2;"+record+"END");},"Noion");
 rejects([&]{parse_dos("<Noion<Incomp>P=.1,T=1000,1200,[H]=2;"+record+"END");},"single");
 rejects([&]{parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2,DEL=H2;"+record+"END");},"single");
 bad=*parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+record+"END").astra_user_species;
 bad[0].atoms[0]=1;rejects([&]{validate_astra_overlay(bad);},"disagree");
 bad.clear();rejects([&]{validate_astra_overlay(bad);},"count");
 check(decode_dos(source,"cp866")==source,"cp866 ascii decode");
 std::cout<<"ASTRA user thermodynamics parser checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
