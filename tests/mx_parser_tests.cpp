#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace ethermo;
namespace {
void check(bool value,const char* message){if(!value)throw std::runtime_error(message);}
void reject(const std::string& input){bool bad=false;try{(void)parse_dos(input);}catch(const std::runtime_error&){bad=true;}check(bad,"invalid MX syntax accepted");}
void check_numeric_prefixes(){
 const std::string salts="<Noion>P=.1,T=1300,(50%NaCl),(50%K1Cl),";
 const auto reference=parse_dos(salts+"MX1=k*NaCl,K*K1Cl;");
 for(const std::string key:{"MX1","MX2"})for(const std::string prefix:{"0","1","12","007"}){
  const auto source=salts+key+"="+prefix+"*NaCl,"+prefix+u8" \uF0DD K1Cl;";
  const auto job=parse_dos(source);
  check(job.source==source && job.mixtures.size()==1 && job.mixtures[0].id==static_cast<unsigned>(key[2]-'0'),"numeric MX source or group changed");
  const auto& components=job.mixtures[0].components;
  check(components.size()==2 && components[0].source_name==prefix+"*NaCl" && components[1].source_name==prefix+"*K1Cl","numeric MX labels lost");
  for(size_t i=0;i<2;++i)check(components[i].atoms==reference.mixtures[0].components[i].atoms,"numeric MX changed formula");
 }
 struct MissingPrefix {std::string input,expected;int column;};
 for(const auto& item:std::array<MissingPrefix,4>{{
     {"MX1=*NaCl,*K1Cl;","K*NaCl",5},{"MX2=K*NaCl,*K1Cl;","K*K1Cl",12},
     {u8"MX1=\uF0DDNa(1.414$0$0$0);","K*Na",5},{u8"MX1=K*Na, \uF0DDK;","K*K",11}}}) {
  bool corrected=false;
  try{(void)parse_dos(salts+"\n"+item.input);}
  catch(const std::runtime_error& e) {
   const std::string message=e.what();
   corrected=message.find("line 2, column "+std::to_string(item.column)+":")!=std::string::npos &&
             message.find(item.input.substr(0,3))!=std::string::npos && message.find(item.expected)!=std::string::npos;
  }
  check(corrected,"missing MX condensate prefix hint or source location");
 }
 const auto mixed=parse_dos(salts+"MX1=k*NaCl,1 2 * K1Cl(1$2$3$4);");
 const auto& component=mixed.mixtures.at(0).components.at(1);
 check(component.source_name=="12*K1Cl" && component.coefficients && component.coefficients->at(3)==4,"numeric MX coefficient lost");
 for(const auto* input:{"MX1=k*NaCl,1*NaCl;","MX1=0*NaCl,12*NACL;","MX1=12*NaCl,MX2=K*NaCl;",
                        u8"MX1=0\uF0DDNaCl,MX2=1*NaCl;","MX1=*NaCl;","MX2=+1*NaCl;","MX1=K*NaCl,-1*K1Cl;","MX2=12*;"})
  reject(salts+input);
}
void check_repeated_groups(){
 const std::string salts="<Noion>V=.01,T=1300,1200,1100,(48%K1Cl),(48%NaCl),(4%Ar),";
 for(const std::string key:{"MX1","MX2"}) {
  const auto source=salts+key+"=K*NaCl,"+key+"=K*K1Cl;";
  const auto job=parse_dos(source);
  check(job.source==source && job.mixtures.size()==1 && job.mixtures[0].id==static_cast<unsigned>(key[2]-'0'),
        "repeated MX assignment started another group");
  const auto& parts=job.mixtures[0].components;
  check(parts.size()==2 && parts[0].source_name=="K*NaCl" && parts[1].source_name=="K*K1Cl" &&
        !parts[0].coefficients && !parts[1].coefficients,"repeated MX lost ideal components");
 }
 const auto split=parse_dos("<Noion<InTE>P=.1,T=1300,[Na]=1,[K]=1,[Ar]=1,"
                            "MX2=K*Na(+1.414$+.001125$0$0),MX1=K*Ar,mx2=K*K(.262$.000878$0$0);");
 check(split.mixtures.size()==2 && split.mixtures[0].id==2 && split.mixtures[0].technical_units &&
       split.mixtures[1].id==1 && split.mixtures[1].components.size()==1,"interleaved MX groups lost order or units");
 const auto& parts=split.mixtures[0].components;
 check(parts.size()==2 && parts[0].coefficients==std::array<double,4>{1.414,.001125,0,0} &&
       parts[1].coefficients==std::array<double,4>{.262,.000878,0,0},"repeated MX coefficients changed");
 for(const auto* input:{"MX1=,MX1=K*NaCl;","MX1=K*NaCl,MX1=;","MX2=K*NaCl,MX2=K*;",
                        "MX1=K*NaCl,MX1=1*NACL;","MX1=K*NaCl,MX2=K*K1Cl,MX1=K*K1Cl;",
                        "MX2=K*NaCl,MX2=K*K1Cl(1$$$$);"})
  reject(salts+input);
 std::string many="<Noion>P=.1,T=1000,[C]=1";
 for(int i=1;i<=4096;++i)many+=",MX1=K*C"+std::to_string(i);
 check(parse_dos(many+";").mixtures.at(0).components.size()==4096,"repeated MX rejected a full group");
 reject(many+",MX1=K*C4097;");
}
void check_short_coefficients(const DosJob& example){
 const std::string source="<NOION<PR0<PRM<STEP>\r\n"
   "Var = Energy, v = 0.01, T = 1300,-50,1100, (100 % K68.1 Na31.9),\r\n"
   "MX1 = k*Na(1.414 $ 0.001125 $ 0.0), k*K(0.262 $ 0.000878 $ 0);";
 const auto demo=parse_dos(source+"\r\n\r\n   Рассчитать давление пара над К-NA эвтектикой.");
 check(demo.source==source && demo.warnings.size()==parse_dos(source).warnings.size()+1 &&
       demo.warnings.back().find("первой точкой с запятой")!=std::string::npos,"DEMO3 lost the task boundary or tail warning");
 const auto& components=demo.mixtures.at(0).components;
 for(size_t i=0;i<2;++i)
  check(components.at(i).coefficients==example.mixtures[0].components[i].coefficients,"DEMO3 differs from EXAMPLE3");
 const auto result=execute_dos(demo,{},nasa_species());
 const auto full=execute_dos(example,{},nasa_species());
 check(result.status=="partial" && result.points.size()==5 && full.points.size()==5,"DEMO3 missing temperatures");
 for(size_t i=0;i<5;++i){
  const auto& state=result.points[i].empirical_mx_result;
  const auto& reference=full.points[i].empirical_mx_result;
  check(state && reference && state->temperature_K==1300.-50.*i && state->pressure_Pa==reference->pressure_Pa &&
        state->correction_J_mol==reference->correction_J_mol,"DEMO3 changed the pressure or mixing correction");
 }
 const std::string base="<Noion>V=.01,T=1300,[K]=1,[Na]=1,";
 for(const std::string key:{"MX1","MX2"}){
  const auto prefix=base+key+"=k*Na(";
  const auto pair=parse_dos(prefix+"1.414),k*K(.262 $ .000878);");
  const auto& parts=pair.mixtures.at(0).components;
  check(parts.at(0).coefficients==std::array<double,4>{1.414,0,0,0} &&
        parts.at(1).coefficients==std::array<double,4>{.262,.000878,0,0},"missing MX zero padding");
  const auto mixed=parse_dos(prefix+"1.414$.001125$.02),k*K(.262$.000878$.05$-2); note");
  const auto& both=mixed.mixtures.at(0).components;
  check(both.at(0).coefficients==std::array<double,4>{1.414,.001125,.02,0} &&
        both.at(1).coefficients==std::array<double,4>{.262,.000878,.05,-2},"mixed MX lengths changed values");
  const auto gaps=parse_dos(prefix+"1.414 $ $ .2),k*K(.262 $ );");
  const auto& g=gaps.mixtures.at(0).components;
  check(g.at(0).coefficients==std::array<double,4>{1.414,0,.2,0} &&
        g.at(1).coefficients==std::array<double,4>{.262,0,0,0},"empty coefficient shifted a later value");
  const auto ends=parse_dos(prefix+"$ .001 $$ -2),k*K( );");
  const auto& e=ends.mixtures.at(0).components;
  check(e.at(0).coefficients==std::array<double,4>{0,.001,0,-2} &&
        e.at(1).coefficients==std::array<double,4>{},"leading or empty MX field was not zero");
  const auto zeros=parse_dos(prefix+"$$$),k*K(1$2$3$);");
  const auto& z=zeros.mixtures.at(0).components;
  check(z.at(0).coefficients==std::array<double,4>{} &&
        z.at(1).coefficients==std::array<double,4>{1,2,3,0},"trailing empty coefficient");
  for(const auto* values:{"$$$$","1$2$3$4$","1$2$3$4$5","1,2","+","1$-","1$2$..2","1$2$abc"})
   reject(prefix+values+"),k*K;");
  reject(prefix+"1$2$3,k*K;");
 }
 reject(source+'\0'+"extra");
 const std::string table="P=.1,T=900,[He]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;\nHe,200,6000,45,5,0,0,0,0,0,0;\n";
 const auto overlay=parse_dos("<Noion<Incomp>"+table+"END");
 check(overlay.astra_overlay_database && overlay.mixtures.size()==1 && overlay.astra_user_species->size()==1,
       "lost MX in Incomp END");
 reject("<Noion<Incomp>"+table+"ENDEND");
 reject("<Noion<Inbibl>"+table+"ENDEND");
 reject("<Noion<Incomp>P=.1,T=1300,[Na]=1,MX1=k*Na; comment");
 reject("<Noion<Inbibl>P=.1,T=1300,[Na]=1,MX1=k*Na; comment");
}
void run(){
 check_numeric_prefixes();
 check_repeated_groups();
 const auto ideal=parse_dos("<Noion>P=.1,T=2100,(50%SiO2),(30%Al2O3),(20%CaO),MX1=k*SiO2,k*Al2O3,k*CaO;");
 check(ideal.mixtures.size()==1 && ideal.mixtures[0].id==1 && ideal.mixtures[0].components.size()==3,"ideal solution not parsed");
 check(ideal.mixtures[0].components[0].source_name=="k*SiO2" && !ideal.mixtures[0].components[0].coefficients,"ideal component changed");
 const auto example=parse_dos("<Noion<Step>V=.01,T=1300,-50,1100,(100%K68.1Na31.9),MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);");
 check(example.mixtures.size()==1 && example.mixtures[0].components.size()==2,"EXAMPLE3 solution not parsed");
 check(example.mixtures[0].components[0].coefficients && std::abs((*example.mixtures[0].components[0].coefficients)[1]-.001125)<1e-14,"coefficient lost");
 check_short_coefficients(example);
 const auto both=parse_dos("<Noion<InTE>P=.1,T=2100,[Si]=1,[Fe]=1,MX1=k*Si, k * Fe(1$2$3$4),MX2=k*C;");
 check(both.mixtures.size()==2 && both.mixtures[0].technical_units && both.mixtures[1].id==2,"two solutions or unit metadata lost");
 for(const auto& input:{"<Noion>P=.1,T=2100,[Si]=1,MX1=Si;","<Noion>P=.1,T=2100,[Si]=1,MX3=k*Si;","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,k*Si;","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,MX2=k*Si;"})reject(input);
 const auto nonideal=parse_dos("<Noion>P=.1,T=1300,[K]=1,[Na]=1,MX1=k*Na(1$0$0$0),k*K;");
 const auto experimental=execute_dos(nonideal,{},nasa_species());
 check(experimental.status=="partial" && experimental.points.size()==1 && experimental.points[0].empirical_mx_result && experimental.points[0].empirical_mx_result->gas_only,"nonideal solution must be explicitly partial");
 bool segment_refused=false;try{(void)prepare_dos_segment_inputs(ideal,nasa_species());}catch(const std::exception& e){segment_refused=std::string(e.what()).find("MX1/MX2")!=std::string::npos;}check(segment_refused,"segmented preparation silently ignored solution");
}
}
int main(){try{run();std::cout<<"MX parser checks passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
