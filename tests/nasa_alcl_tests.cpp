#include "species_catalog.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
using namespace ethermo;
static void check(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
int main(){const auto& data=nasa_species();
const char* names[]={"Al2","AlH","AlH2","AlH3","HAlO","HAlO2","AlO2H2","AlO3H3","AlOCl","AlOCl2","AlHCl","AlH2Cl","AlHCl2","AlOHCl","AlO2H2Cl","AlOHCl2","AlN","AlC"};
ElementVector inventory{};for(const char* x:{"Al","H","O","Cl","N","C"})inventory[*element_index(x)]=1;
const auto selected=automatic_candidates(inventory,1500,1500,false,data);
for(const char* name:names){const auto& sp=find_species(data,name);check(!sp.condensed && sp.charge==0,"phase or charge");check(sp.intervals.front().minimum_K==300 && sp.intervals.back().maximum_K==6000,"temperature ranges");check(std::find(selected.begin(),selected.end(),name)!=selected.end(),"auto selection missing");for(double t:{300.,1500.,5000.}){auto q=nasa_properties(sp,t);check(std::isfinite(q.h_J_mol)&&std::isfinite(q.s_J_mol_K)&&std::isfinite(q.cp_J_mol_K),"NASA property");}bool rejected=false;try{(void)nasa_properties(sp,298.);}catch(const std::runtime_error&){rejected=true;}check(rejected,"298 K outside NASA range");}
const auto& isomer=find_species(data,"HAlO");const auto& other=find_species(data,"AlOH");check(isomer.name!=other.name && isomer.atoms==other.atoms,"separate isomers");check(std::find(selected.begin(),selected.end(),"AlOH")!=selected.end(),"existing isomer absent");
const auto& hydroxide=find_species(data,"AlO2H2Cl");check(hydroxide.atoms[*element_index("Al")]==1 && hydroxide.atoms[*element_index("H")]==2 && hydroxide.atoms[*element_index("O")]==2 && hydroxide.atoms[*element_index("Cl")]==1,"hydroxide formula");
return 0;}
