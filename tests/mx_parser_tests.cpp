#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace ethermo;
namespace {
void check(bool value,const char* message){if(!value)throw std::runtime_error(message);}
void reject(const std::string& input){bool bad=false;try{(void)parse_dos(input);}catch(const std::runtime_error&){bad=true;}check(bad,"invalid MX syntax accepted");}
void run(){
 const auto ideal=parse_dos("<Noion>P=.1,T=2100,(50%SiO2),(30%Al2O3),(20%CaO),MX1=k*SiO2,k*Al2O3,k*CaO;");
 check(ideal.mixtures.size()==1 && ideal.mixtures[0].id==1 && ideal.mixtures[0].components.size()==3,"ideal solution not parsed");
 check(ideal.mixtures[0].components[0].source_name=="k*SiO2" && !ideal.mixtures[0].components[0].coefficients,"ideal component changed");
 const auto example=parse_dos("<Noion<Step>V=.01,T=1300,-50,1100,(100%K68.1Na31.9),MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);");
 check(example.mixtures.size()==1 && example.mixtures[0].components.size()==2,"EXAMPLE3 solution not parsed");
 check(example.mixtures[0].components[0].coefficients && std::abs((*example.mixtures[0].components[0].coefficients)[1]-.001125)<1e-14,"coefficient lost");
 const auto both=parse_dos("<Noion<InTE>P=.1,T=2100,[Si]=1,[Fe]=1,MX1=k*Si, k * Fe(1$2$3$4),MX2=k*C;");
 check(both.mixtures.size()==2 && both.mixtures[0].technical_units && both.mixtures[1].id==2,"two solutions or unit metadata lost");
 for(const auto& input:{"<Noion>P=.1,T=2100,[Si]=1,MX1=Si;","<Noion>P=.1,T=2100,[Si]=1,MX3=k*Si;","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si(1$2$3);","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,k*Si;","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,MX2=k*Si;","<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,MX1=k*Fe;"})reject(input);
 const auto nonideal=parse_dos("<Noion>P=.1,T=1300,[K]=1,[Na]=1,MX1=k*Na(1$0$0$0),k*K;");
 const auto experimental=execute_dos(nonideal,{},nasa_species());
 check(experimental.status=="partial" && experimental.points.size()==1 && experimental.points[0].empirical_mx_result && experimental.points[0].empirical_mx_result->gas_only,"nonideal solution must be explicitly partial");
 bool segment_refused=false;try{(void)prepare_dos_segment_inputs(ideal,nasa_species());}catch(const std::exception& e){segment_refused=std::string(e.what()).find("MX1/MX2")!=std::string::npos;}check(segment_refused,"segmented preparation silently ignored solution");
}
}
int main(){try{run();std::cout<<"MX parser checks passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
