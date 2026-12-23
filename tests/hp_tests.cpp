#include "thermo.hpp"
#include "ideal_equilibrium.hpp"
#include "command.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
void ck(bool b,const char* m){if(!b)throw std::runtime_error(m);}
void near(double a,double b,double t,const char* m){if(!std::isfinite(a)||std::abs(a-b)>t) {std::cerr<<m<<" expected "<<b<<" got "<<a<<'\n';throw std::runtime_error(m);}}
template<class F> void reject(F f,const char* m){try{f();}catch(const std::exception&){return;}throw std::runtime_error(m);}
double json_atom(const std::string& text,const std::string& object,char element){
 const auto mass=text.find("\"mass_input\":{");ck(mass!=std::string::npos,"mass object missing");
 auto pos=text.find("\""+object+"\":{",mass);ck(pos!=std::string::npos,"atom object missing");auto end=text.find('}',pos);ck(end!=std::string::npos,"atom object malformed");
 auto key=text.find(std::string("\"")+element+"\":",pos);ck(key!=std::string::npos && key<end,"atom missing");key+=4;
 size_t used=0;double value=std::stod(text.substr(key,end-key),&used);ck(used>0 && std::isfinite(value),"invalid atom number");return value;
}
std::string json_warnings(const std::string& text,size_t start,size_t limit){
 auto pos=text.find("\"warnings\":[",start);ck(pos!=std::string::npos && pos<limit,"warnings missing");auto end=text.find(']',pos);ck(end!=std::string::npos && end<limit,"warnings malformed");return text.substr(pos,end-pos+1);
}
void ionized_graphite() {
 const auto& data=nasa_species();
 const double h=nasa_properties(find_species(data,"C(gr)"),2000).h_J_mol;
 HPRequest p{standard_pressure,h,1800,2200,{1},{"C","C+","e-","C(gr)"},"user_direct",{},true,false};
 const auto probe=[&](double t){return solve(Request{t,p.pressure_Pa,p.element_moles,p.candidates,true},data);};
 const auto answer=solve_hp_with_evaluator(p,data,probe,200);
 near(answer.tp_result.temperature_K,2000,.001,"ionized graphite HP temperature");
 ck(answer.tp_result.ionized && answer.tp_result.properties.ideal_gas_volume_m3==0,"ionized graphite HP phase");
 reject([&]{solve_hp_with_evaluator(p,data,[&](double t){
   auto v=probe(t);v.charge_residual_mol=1e-14;return v;
 },200);},"ionized graphite HP accepted nonzero charge residual");
 reject([&]{solve_hp_with_evaluator(p,data,[&](double t){
   auto v=probe(t);auto& a=v.amounts;
   a.erase(std::remove_if(a.begin(),a.end(),[](const Amount& x){return x.name=="e-";}),a.end());return v;
 },200);},"ionized graphite HP accepted missing electron");
 // A constant offset would still give a bracketed root at a different T.
 reject([&]{solve_hp_with_evaluator(p,data,[&](double t){
   auto v=probe(t);v.properties.enthalpy_J+=10;return v;
 },200);},"ionized graphite HP accepted altered enthalpy without bracket search");
 reject([&]{solve_hp_with_evaluator(p,data,[&](double t){
   auto v=probe(t);
   for(auto& a:v.amounts)if(a.charge)a.moles=1e-12;
   return v;
 },200);},"ionized graphite HP accepted charged gas with zero volume");
}
int main(){try{
 ionized_graphite();
 const auto& d=nasa_species();
 // Ionized HP uses a neutral-charge TP solve at every trial, including probes.
 Request ion_tp{4000,10000,{0,0,2,0},{"O","O2","O+","O-","O2+","O2-","e-"},true};
 const auto ion_reference=solve(ion_tp,d);
 HPRequest ion_hp{10000,ion_reference.properties.enthalpy_J,3500,4500,ion_tp.element_moles,ion_tp.candidates,"user_direct",{},true};
 const auto ion_result=solve_hp(ion_hp,d);
 ck(ion_result.tp_result.ionized,"HP lost ionization mode");
 near(ion_result.tp_result.temperature_K,4000,0.001,"ionized HP TP consistency");
 ck(std::abs(ion_result.enthalpy_residual_J)<=1.00001e-8*ion_result.energy_scale_J,"ionized HP enthalpy residual");
 ck(std::abs(ion_result.tp_result.charge_residual_mol)<1e-10,"ionized HP charge residual");
 for(int fail_call=1;fail_call<=5;++fail_call) {
   int calls=0;
   reject([&]{solve_hp_with_evaluator(ion_hp,d,[&](double t){
     auto q=ion_tp;q.temperature_K=t;auto v=solve(q,d);
     if(++calls==fail_call) {
       if(fail_call==1)v.ionized=false;
       else if(fail_call==2)v.charge_residual_mol=std::numeric_limits<double>::quiet_NaN();
       else if(fail_call==3)v.charge_residual_mol=1;
       else if(fail_call==4) {for(auto& x:v.amounts)if(x.name=="e-")x.charge=0;}
       else {for(auto& x:v.amounts)if(x.name=="e-")x.moles*=2;}
     }
     return v;
   },200);},"ionized HP accepted an invalid inner TP charge result");
   ck(calls==fail_call,"ionized HP rejected before the intentionally corrupted TP point");
 }
 auto no_e=ion_hp;no_e.candidates.erase(std::remove(no_e.candidates.begin(),no_e.candidates.end(),"e-"),no_e.candidates.end());
 reject([&]{solve_hp(no_e,d);},"ionized HP accepted missing electron");
 auto no_ion=ion_hp;no_ion.ionized=false;reject([&]{solve_hp(no_ion,d);},"neutral HP accepted ion candidates");
 auto out_of_range=ion_hp;out_of_range.maximum_K=6500;reject([&]{solve_hp(out_of_range,d);},"ionized HP accepted partially covered ion range");
 // Neutral fixed species can coexist with ionized free gases; fixed Ar is
 // outside candidates and its entire element inventory is consumed.
 auto fixed_ion_tp=ion_tp;fixed_ion_tp.element_moles[*element_index("Ar")]=1;fixed_ion_tp.fixed_species={{"Ar",1}};
 const auto fixed_ion_reference=solve(fixed_ion_tp,d);
 HPRequest fixed_ion{10000,fixed_ion_reference.properties.enthalpy_J,3500,4500,fixed_ion_tp.element_moles,fixed_ion_tp.candidates,"user_direct",{},true};
 fixed_ion.fixed_species={{"Ar",1}};
 const auto fixed_ion_result=solve_hp(fixed_ion,d);
 near(fixed_ion_result.tp_result.temperature_K,4000,.001,"ionized HP with neutral FIX temperature");
 ck(fixed_ion_result.tp_result.ionized && fixed_ion_result.tp_result.max_kkt_residual<1e-8,"ionized fixed HP model and KKT");
 ck(std::abs(fixed_ion_result.tp_result.charge_residual_mol)<1e-10 && std::abs(fixed_ion_result.enthalpy_residual_J)<=1.00001e-8*fixed_ion_result.energy_scale_J,"ionized fixed HP charge and energy");
 ck(std::any_of(fixed_ion_result.tp_result.amounts.begin(),fixed_ion_result.tp_result.amounts.end(),[](const Amount& x){return x.name=="Ar" && x.moles==1;}),"ionized HP omitted fixed Ar");
 {
  // Independent closed-form charged FIX: all three gases have Cp=2.5R.
  Interval cp{500,1500,{}};cp.coefficients[2]=2.5;
  Species h{"H",{0,1,0,0},false,{cp},false,0,"fixture"};
  Species hp{"H+",{0,1,0,0},false,{cp},false,0,"fixture",1};
  Species e{"e-",{},false,{cp},false,0,"fixture",-1};
  const std::vector<Species> plasma{h,hp,e};
  HPRequest full_ion{standard_pressure,5*gas_constant*1000,500,1500,{0,1,0,0},{"e-"},"user_direct",{},true};
  full_ion.fixed_species={{"H+",1}};
  const auto balanced=solve_hp(full_ion,plasma).tp_result;
  near(balanced.temperature_K,1000,1e-4,"HP fixed cation temperature");
  ck(balanced.charge_residual_mol==0 && balanced.amounts.size()==2 &&
     std::any_of(balanced.amounts.begin(),balanced.amounts.end(),[](const Amount& a){return a.name=="e-" && a.moles==1;}),
     "HP fixed cation missing balancing electron");
  full_ion.candidates.clear();
  reject([&]{solve_hp(full_ion,plasma);},"HP accepted fixed cation without electron");
  for(bool fix_e:{false,true}) {
   Request tp{1000,standard_pressure,{0,1,0,0},fix_e?std::vector<std::string>{"H","H+"}:std::vector<std::string>{"H","e-"},true};
   tp.fixed_species={{fix_e?"e-":"H+",.25}};
   const auto ref=solve(tp,plasma);
   HPRequest hp_req{standard_pressure,3.125*gas_constant*1000,500,1500,tp.element_moles,tp.candidates,"user_direct",{},true};hp_req.fixed_species=tp.fixed_species;
   const auto result=solve_hp(hp_req,plasma);
   near(result.tp_result.temperature_K,1000,1e-4,"charged fixed HP temperature");
   near(result.tp_result.properties.enthalpy_J,ref.properties.enthalpy_J,1e-4,"charged fixed HP enthalpy");
   for(const auto& item:result.tp_result.amounts) {
    const double expected=item.name=="H"?.75:.25;
    near(item.moles,expected,1e-9,"charged fixed HP amount");
   }
   ck(result.tp_result.amounts.size()==3 && std::abs(result.tp_result.charge_residual_mol)<1e-10 && result.tp_result.max_kkt_residual<1e-8,"charged fixed HP balance");
   auto neutral=hp_req;neutral.ionized=false;reject([&]{solve_hp(neutral,plasma);},"neutral HP accepted charged FIX");
   auto short_fixed=plasma;for(auto& species:short_fixed)if(species.name==tp.fixed_species[0].first)species.intervals[0].minimum_K=600;
   reject([&]{solve_hp(hp_req,short_fixed);},"HP ignored charged FIX data range outside candidates");
   int calls=0;reject([&]{solve_hp_with_evaluator(hp_req,plasma,[&](double t){auto trial=tp;trial.temperature_K=t;auto state=solve(trial,plasma);if(++calls==2)for(auto& a:state.amounts)if(a.name==tp.fixed_species[0].first)a.moles=.2;return state;},200);},"HP accepted altered charged FIX on probe");
   ck(calls==2,"charged HP corruption probe not reached");
  }
  auto insufficient=HPRequest{standard_pressure,0,500,1500,{0,1,0,0},{"H","H+"},"user_direct",{},true};insufficient.fixed_species={{"e-",2}};
  reject([&]{solve_hp(insufficient,plasma);},"HP accepted uncompensatable fixed electron");
  Interval plus_cp=cp,minus_cp=cp;plus_cp.coefficients[8]=-25;minus_cp.coefficients[8]=-50;
  Species h2p{"H2+",{0,2,0,0},false,{plus_cp},false,0,"fixture",1},hm{"H-",{0,1,0,0},false,{minus_cp},false,0,"fixture",-1};
  auto trace_data=plasma;trace_data.push_back(h2p);trace_data.push_back(hm);
  Request trace{1000,standard_pressure,{0,2.25,0,0},{"H","H2+","H-"},true};trace.fixed_species={{"H+",.25},{"e-",.25}};
  const auto trace_ref=solve(trace,trace_data);
  HPRequest trace_hp{standard_pressure,trace_ref.properties.enthalpy_J,900,1100,trace.element_moles,trace.candidates,"user_direct",{},true};trace_hp.fixed_species=trace.fixed_species;
  int calls=0;bool rejected_trace=false;
  try {solve_hp_with_evaluator(trace_hp,trace_data,[&](double t){auto q=trace;q.temperature_K=t;auto state=solve(q,trace_data);++calls;for(auto& a:state.amounts)if(a.name=="H2+")a.moles*=1000;return state;},200);}
  catch(const std::runtime_error& ex){rejected_trace=std::string(ex.what()).find("residual charge failed relative verification")!=std::string::npos;}
  ck(calls==1 && rejected_trace,"HP accepted hidden trace charge imbalance");
 }
 Interval one{500,1200,{}}; one.coefficients[2]=3.5;
 Species h2{"H2",{0,2,0,0},false,{one},false,0,"synthetic NASA9"};
 {
  // Independent closed-form neutral HP fixture: g(H2)=2*g(H), so at 1 bar
  // n(H)^2/(n(H2)*n_gas)=1 even with fixed Ar dilution. Cp per atom is 2.5R.
  Interval atom_range{500,1200,{}};atom_range.coefficients[2]=2.5;
  Interval molecule_range=atom_range;molecule_range.coefficients[2]=5;
  Species ah{"H",{0,1,0,0},false,{atom_range},false,0,"controlled NASA9"};
  Species ah2{"H2",{0,2,0,0},false,{molecule_range},false,0,"controlled NASA9"};
  Species ar{"Ar",{},false,{atom_range},false,0,"controlled NASA9"};ar.atoms[*element_index("Ar")]=1;
  Species arh{"ArH",{},false,{Interval{800,1000,atom_range.coefficients}},false,0,"short-range NASA9"};
  arh.atoms[*element_index("Ar")]=1;arh.atoms[1]=1;
  const std::vector<Species> fixed_data{ah,ah2,ar,arh};
  HPRequest f{100000,7.5*gas_constant*900,500,1200,{0,2,0,0},{"H","H2","ArH"},"user_direct",{}};
  f.element_moles[*element_index("Ar")]=1;f.fixed_species={{"Ar",1}};
  for(bool search:{false,true}) {
   f.search_bracket=search;
   const auto result=solve_hp(f,fixed_data);
   const double a=(std::sqrt(41.0)-1)/10;
   near(result.tp_result.temperature_K,900,0.0001,"fixed gas HP analytic temperature");
   const auto get=[&](const std::string& n){for(const auto& x:result.tp_result.amounts)if(x.name==n)return x.moles;throw std::runtime_error("HP fixed fixture missing "+n);};
   near(get("H"),2*a,1e-8,"fixed gas HP analytic H");near(get("H2"),1-a,1e-8,"fixed gas HP analytic H2");
   near(get("Ar"),1,0,"fixed gas HP amount");
   ck(std::none_of(result.tp_result.amounts.begin(),result.tp_result.amounts.end(),[](const Amount& x){return x.name=="ArH";}),"HP retained zero-budget element candidate");
   ck(std::abs(result.enthalpy_residual_J)<=1.00001e-8*result.energy_scale_J && result.tp_result.max_kkt_residual<1e-8,"fixed HP energy and KKT");
   near(result.tp_result.element_residuals_mol[*element_index("Ar")],0,1e-10,"fixed HP exhausted element balance");
  }
  Interval solid_range=atom_range;solid_range.coefficients[2]=2;
  Species solid{"C(gr)",{1,0,0,0},true,{solid_range},false,0,"controlled NASA9"};
  HPRequest fs{100000,7*gas_constant*900,500,1200,{1,2,0,0},{"H","H2"},"user_direct",{}};
  fs.fixed_species={{"C(gr)",1}};
  const auto solid_result=solve_hp(fs,{ah,ah2,solid});
  near(solid_result.tp_result.temperature_K,900,0.0001,"fixed solid HP analytic temperature");
  const auto it=std::find_if(solid_result.tp_result.amounts.begin(),solid_result.tp_result.amounts.end(),[](const Amount& x){return x.name=="C(gr)";});
  ck(it!=solid_result.tp_result.amounts.end() && it->moles==1 && it->condensed,"fixed solid HP amount");
  ck(std::abs(solid_result.enthalpy_residual_J)<=1.00001e-8*solid_result.energy_scale_J,"fixed solid HP enthalpy");
  auto invalid_fixed=f;invalid_fixed.fixed_species={{"Ar",2}};
  reject([&]{(void)solve_hp(invalid_fixed,fixed_data);},"HP fixed exceeds balance");
  invalid_fixed=f;invalid_fixed.fixed_species={{"Ar",1},{"Ar",1}};
  reject([&]{(void)solve_hp(invalid_fixed,fixed_data);},"HP duplicate fixed");
  invalid_fixed=f;invalid_fixed.fixed_species={{"Ar",-1}};
  reject([&]{(void)solve_hp(invalid_fixed,fixed_data);},"HP negative fixed");
  auto full=f;full.fixed_species={{"Ar",1},{"H2",1}};
  for(bool empty:{false,true}) {
   if(empty)full.candidates.clear();
   const auto state=solve_hp(full,fixed_data);
   near(state.tp_result.temperature_K,900,1e-4,"fully fixed HP temperature");
   ck(state.tp_result.amounts.size()==2 && std::abs(state.enthalpy_residual_J)<=1.00001e-8*state.energy_scale_J,
      "fully fixed HP energy or composition");
   for(const auto& a:state.tp_result.amounts)ck((a.name=="Ar" || a.name=="H2") && a.moles==1,"fully fixed HP amount");
  }
  invalid_fixed=f;invalid_fixed.candidates.clear();
  reject([&]{solve_hp(invalid_fixed,fixed_data);},"HP accepted free atoms without candidates");
  auto no_gas=fs;no_gas.element_moles[1]=0;no_gas.candidates.clear();no_gas.enthalpy_J=2*gas_constant*900;
  reject([&]{solve_hp(no_gas,{solid});},"HP accepted fully fixed solid without gas");
  invalid_fixed=f;invalid_fixed.minimum_K=400;
  reject([&]{(void)solve_hp(invalid_fixed,fixed_data);},"HP fixed outside data interval");
  // Fixed data are mandatory even when the species is absent from candidates.
  auto short_fixed=fixed_data;short_fixed[2].intervals={Interval{800,1000,atom_range.coefficients}};
  reject([&]{(void)solve_hp(f,short_fixed);},"HP ignored fixed outside candidate data range");
  reject([&]{solve_hp(full,short_fixed);},"fully fixed HP ignored missing data");
  f.search_bracket=false;
  for(int kind=0;kind<4;++kind) {
   reject([&]{(void)solve_hp_with_evaluator(f,fixed_data,[&](double t){
    Request q{t,f.pressure_Pa,f.element_moles,f.candidates};q.fixed_species=f.fixed_species;auto v=solve(q,fixed_data);
    if(kind==0)for(auto& x:v.amounts)if(x.name=="Ar")x.moles=.5;
    if(kind==1)v.properties.enthalpy_J+=10000;
    if(kind==2)v.amounts.erase(std::remove_if(v.amounts.begin(),v.amounts.end(),[](const Amount& x){return x.name=="Ar";}),v.amounts.end());
    if(kind==3)v.amounts.push_back({"ArH",false,1e-15});
    return v;
   },200);},"HP accepted corrupted fixed inner TP");
  }
  auto zero_fixed=f;zero_fixed.fixed_species.push_back({"H2",0});
  reject([&]{(void)solve_hp_with_evaluator(zero_fixed,fixed_data,[&](double t){
   Request q{t,zero_fixed.pressure_Pa,zero_fixed.element_moles,zero_fixed.candidates};q.fixed_species=zero_fixed.fixed_species;auto v=solve(q,fixed_data);
   for(auto& x:v.amounts) {if(x.name=="H")x.moles-=.2;else if(x.name=="H2")x.moles=.1;}
   return v; // Preserves element balance and enthalpy but violates FIX.
  },200);},"HP accepted fixed-amount violation preserving balance and energy");
 }
 for(double scale:{1e-10,1.0,1e6}) {
  HPRequest r{100000,26190.557247182704*scale,500,1200,{0,2*scale,0,0},{"H2"},"user_direct",{}};
  auto x=solve_hp(r,{h2}); near(x.tp_result.temperature_K,900,0.0001,"synthetic HP");
  ck(std::abs(x.enthalpy_residual_J)<=1.00001e-8*x.energy_scale_J,"scaled energy residual");
 }
 auto zero_h=h2;zero_h.intervals[0].coefficients[7]=-3.5*900;
 for(double scale:{1e-10,1.0,1e6}) { HPRequest r{100000,0,500,1200,{0,2*scale,0,0},{"H2"},"user_direct",{}};auto z=solve_hp(r,{zero_h});near(z.tp_result.temperature_K,900,0.0001,"zero target HP");ck(std::abs(z.enthalpy_residual_J)<=1.00001e-8*z.energy_scale_J,"zero target residual"); }
 HPRequest water{101325,-1.824075255979369e-5,2500,3500,{0,4,2,0},{"H2","O2","H","O","OH","H2O"},"user_direct",{}};
 for(double scale:{1e-10,1.0,1e6}) { auto r=water; for(auto& x:r.element_moles)x*=scale; r.enthalpy_J*=scale; auto x=solve_hp(r,d); near(x.tp_result.temperature_K,3074.5311798798216,0.1,"Cantera HP"); ck(std::abs(x.enthalpy_residual_J)<=1.00001e-8*x.energy_scale_J,"water energy residual"); ck(x.tp_result.max_kkt_residual<=1e-8,"water KKT"); }
 auto endpoint=HPRequest{100000,3.5*gas_constant*500,500,1200,{0,2,0,0},{"H2"},"user_direct",{}};
 near(solve_hp(endpoint,{h2}).tp_result.temperature_K,500,1e-8,"endpoint");
 endpoint.enthalpy_J=3.5*gas_constant*1200; near(solve_hp(endpoint,{h2}).tp_result.temperature_K,1200,1e-8,"upper endpoint");
 for(double scale:{1e-10,1.0,1e6}) for(double t:{500.,1200.}) {
   auto edge=endpoint;edge.element_moles[1]=2*scale;edge.enthalpy_J=3.5*gas_constant*t*scale;
   near(solve_hp(edge,{h2}).tp_result.temperature_K,t,1e-8,"scaled endpoint");
   auto zero_edge=h2;zero_edge.intervals[0].coefficients[7]=-3.5*t;edge.enthalpy_J=0;
   near(solve_hp(edge,{zero_edge}).tp_result.temperature_K,t,1e-8,"zero-H scaled endpoint");
   edge.enthalpy_J=scale*1e-12;near(solve_hp(edge,{zero_edge}).tp_result.temperature_K,t,1e-8,"near-zero H endpoint");
 }
 auto invalid=water; invalid.minimum_K=-1; reject([&]{solve_hp(invalid,d);},"negative bracket accepted"); invalid=water;invalid.maximum_K=invalid.minimum_K; reject([&]{solve_hp(invalid,d);},"empty bracket accepted");
 invalid=water;invalid.minimum_K=3500;invalid.maximum_K=2500;reject([&]{solve_hp(invalid,d);},"reverse bracket accepted");
 invalid=water;invalid.candidates.push_back("C(gr)");ck(solve_hp(invalid,d).tp_result.temperature_K>0,"incompatible graphite must not prevent HP");
 // Cantera 3.2 Gibbs, NASA9, identical species at 1800 K and 1 bar:
 // n(C(gr))=0.9984369995108698 mol, H=122900.71733127248 J.
 HPRequest soot{100000,122900.71733127248,1700,1900,{1,4,0,0},{"CH4","H2","H","C(gr)"},"user_direct",{}};
 const auto soot_hp=solve_hp(soot,d); near(soot_hp.tp_result.temperature_K,1800,0.001,"HP with graphite temperature");
 auto graphite=std::find_if(soot_hp.tp_result.amounts.begin(),soot_hp.tp_result.amounts.end(),[](const Amount& a){return a.name=="C(gr)";});
 ck(graphite!=soot_hp.tp_result.amounts.end(),"graphite missing"); near(graphite->moles,0.9984369995108698,1e-7,"HP graphite amount");
 ck(soot_hp.tp_result.max_kkt_residual<=1e-8 && std::abs(soot_hp.enthalpy_residual_J)<=1.00001e-8*soot_hp.energy_scale_J,"HP graphite residuals");
 const auto auto_soot=execute_command({"--pressure-pa","100000","--enthalpy-j","122900.71733127248","--t-min","1700","--t-max","1900","--element","C=1","--element","H=4"},d);
 ck(auto_soot.exit_code==0 && auto_soot.text.find("C(gr)")!=std::string::npos,"automatic HP did not include graphite");
 auto jump_with_solid=soot; jump_with_solid.enthalpy_J=0;
 reject([&]{solve_hp_with_evaluator(jump_with_solid,d,[&](double t){
   auto state=solve(Request{t,jump_with_solid.pressure_Pa,jump_with_solid.element_moles,jump_with_solid.candidates},d);
   state.properties.enthalpy_J=t<1800?-100000:100000;
   return state;
 },200);},"HP returned a fabricated root across a phase enthalpy jump");
 // The data for the solid and liquid phases meet at 2327 K. A target in
 // their latent-heat gap needs coexistence, not interpolation across a jump.
 HPRequest melt{100000,-1362558.4338812,2300,2350,{}, {"Al","O2","Al2O3(a)","Al2O3(L)"},"user_direct",{}};
 melt.element_moles[*element_index("Al")]=2; melt.element_moles[*element_index("O")]=3;
 reject([&]{solve_hp(melt,d);},"unsupported melting interval accepted");
 reject([&]{execute_command({"--pressure-pa","100000","--enthalpy-j","-190394.15938366574","--t-min","2000","--t-max","3000","--element","Al=2","--element","O=3"},d);},"automatic HP omitted partially available alumina phases");
 auto partial_gas=d; auto short_h2=find_species(d,"H2"); short_h2.name="short_H2"; short_h2.intervals={Interval{2200,2800,one.coefficients}}; partial_gas.push_back(short_h2);
 reject([&]{execute_command({"--pressure-pa","100000","--enthalpy-j","0","--t-min","2100","--t-max","2900","--element","H=2"},partial_gas);},"automatic HP omitted partially available gas");
 auto short_h999=short_h2;short_h999.name="H999";short_h999.atoms={0,999,0,0};
 const std::vector<Species> del_data{find_species(d,"H2"),short_h999};
 auto del_job=parse_dos("<Noion>P=.1,I=0,[H]=2,DEL=H999;");
 del_job.enthalpy_kJ_kg=solve(Request{2500,100000,del_job.elements,{"H2"}},del_data).properties.enthalpy_J/1000;
 DosOptions del_options;del_options.t_min=2100;del_options.t_max=2900;
 const auto del_result=execute_dos(del_job,del_options,del_data);
 ck(del_result.status=="complete" && del_result.excluded_species==std::vector<std::string>{"H999"},"DEL must precede automatic HP bracket validation");
 invalid=water;invalid.enthalpy_J=1e15;reject([&]{solve_hp(invalid,d);},"unbracketed target accepted");
 invalid=water;invalid.minimum_K=100;reject([&]{solve_hp(invalid,d);},"outside NASA accepted");
 auto gap=h2;gap.intervals={{500,700,one.coefficients},{800,1200,one.coefficients}};
 HPRequest synth{100000,26190.557247182704,500,1200,{0,2,0,0},{"H2"},"user_direct",{}};
 auto searchable=synth;searchable.search_bracket=true;
 // One cooperative context follows HP through real TP and external callbacks.
 {
  using Clock=CalculationBudget::Clock;const auto start=Clock::time_point{},deadline=start+std::chrono::seconds(1);
  auto hp_request=synth;const auto baseline=json(solve_hp(hp_request,{h2}));
  size_t nested_calls=0;CalculationBudget nested(deadline,[&]{++nested_calls;return start;});hp_request.budget=&nested;
  ck(json(solve_hp(hp_request,{h2}))==baseline,"HP budget changed normal result");
  size_t outer_calls=0;CalculationBudget outer(deadline,[&]{++outer_calls;return start;});hp_request.budget=&outer;
  const auto external=solve_hp_with_evaluator(hp_request,{h2},[&](double t){return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});},200);
  ck(json(external)==baseline && nested_calls>outer_calls+20,"HP did not propagate budget into TP");
  size_t timed_calls=0;CalculationBudget inner_deadline(deadline,[&]{return ++timed_calls>outer_calls+5?deadline:start;});hp_request.budget=&inner_deadline;bool inner_caught=false;
  try {(void)solve_hp(hp_request,{h2});}catch(const CalculationCancelled& e){inner_caught=e.reason()==CalculationCancelled::Reason::deadline;}
  ck(inner_caught,"HP did not stop inside nested TP");
  bool caught=false;CalculationBudget cancelled;cancelled.cancel();hp_request.budget=&cancelled;
  try {(void)solve_hp(hp_request,{h2});}catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::cancelled;}
  ck(caught,"HP entry cancellation not propagated");
  auto fake_now=start;CalculationBudget timeout(deadline,[&]{return fake_now;});hp_request.budget=&timeout;int probes=0;caught=false;
  try {(void)solve_hp_with_evaluator(hp_request,{h2},[&](double t){++probes;auto result=solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});fake_now=deadline;return result;},200);}
  catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::deadline;}
  ck(caught && probes==1,"HP did not check deadline after callback");
  // Callback numerical failure must not swallow a simultaneously requested
  // stop as an unsuccessful bracket-search probe.
  CalculationBudget interrupted;hp_request.budget=&interrupted;hp_request.search_bracket=true;probes=0;caught=false;
  try {(void)solve_hp_with_evaluator(hp_request,{h2},[&](double t)->Result {++probes;if(probes==1)throw TPNumericalError("first probe failure");if(probes==3){interrupted.cancel();throw TPNumericalError("cancelled probe");}return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});},200);}
  catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::cancelled;}
  ck(caught && probes==3,"HP fallback swallowed cancellation");
  CalculationBudget strict_stop;hp_request.budget=&strict_stop;caught=false;
  try {(void)solve_hp_with_evaluator(hp_request,{h2},[&](double t)->Result {if(t<650)throw TPNumericalError("outside range");if(std::abs(t-900)<.001){strict_stop.cancel();return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});}return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});},200);}
  catch(const CalculationCancelled& e){caught=e.reason()==CalculationCancelled::Reason::cancelled;}
  ck(caught,"HP strict bracket wrapped cancellation");
 }
 const auto sampled=solve_hp_with_evaluator(searchable,{h2},[&](double t){
   if(t<650)throw TPNumericalError("injected numeric failure");
   return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
 },200);
 near(sampled.tp_result.temperature_K,900,0.0001,"searched HP root");
 ck(sampled.requested_temperature_bracket_K && sampled.searched_temperature_bracket_K &&
    (*sampled.requested_temperature_bracket_K)[0]==500 && (*sampled.searched_temperature_bracket_K)[0]>=650,
    "searched HP range provenance");
 ck(std::any_of(sampled.warnings.begin(),sampled.warnings.end(),[](const std::string& w){return w.find("global uniqueness")!=std::string::npos;}) &&
    std::any_of(sampled.warnings.begin(),sampled.warnings.end(),[](const std::string& w){return w.find("injected numeric failure")!=std::string::npos;}),"searched HP failure warnings");
 ck(json(sampled).find("requested_temperature_bracket_K")!=std::string::npos && json(sampled).find("searched_temperature_bracket_K")!=std::string::npos,"searched HP JSON range provenance");
 // 850 K is the first successful sample and exactly the target root. The
 // lower ambiguity probe must stay inside the selected [850, 860.9375] K.
 auto edge_search=searchable;edge_search.enthalpy_J=solve(Request{850,100000,{0,2,0,0},{"H2"}},{h2}).properties.enthalpy_J;
 const auto edge_result=solve_hp_with_evaluator(edge_search,{h2},[&](double t){
   if(t<850)throw TPNumericalError("outside valid interval");
   return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
 },200);
 near(edge_result.tp_result.temperature_K,850,1e-8,"searched HP boundary root");
 reject([&]{solve_hp_with_evaluator(edge_search,{h2},[&](double t){
   if(t<850)throw TPNumericalError("outside valid interval");
   auto result=solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
   if(t<=850.1)result.properties.enthalpy_J=edge_search.enthalpy_J;
   return result;
 },200);},"searched HP accepted flat boundary root");
 // A numerical miss at the lower end forces an interior bracket. A
 // later phase failure must still reach the MX interval handler by type.
 for(bool at_neighbor:{false,true})for(bool indeterminate:{false,true}) {
  bool preserved=false;
  try {
   (void)solve_hp_with_evaluator(at_neighbor?edge_search:searchable,{h2},[&](double t){
    if(t<(at_neighbor?850:650))throw TPNumericalError("outside range");
    if(at_neighbor?(t>850 && t<850.1):std::abs(t-900)<.001) {
     if(indeterminate)throw MXPhaseIndeterminate();
     throw TPSingularError("singular");
    }
    return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
   },200);
  } catch(const TPSingularError& e){preserved=!indeterminate && std::string(e.what())=="singular";}
    catch(const MXPhaseIndeterminate&){preserved=indeterminate;}
  ck(preserved,"searched HP lost the phase failure during refinement");
 }
 int invalid_calls=0;
 reject([&]{solve_hp_with_evaluator(searchable,{h2},[&](double){++invalid_calls;throw std::runtime_error("invalid data");return Result{};},200);},"searched HP swallowed invalid data");
 ck(invalid_calls==1,"searched HP retried invalid data");
 auto invalid_search=searchable;invalid_search.element_moles[1]=-1;
 invalid_calls=0;
 reject([&]{solve_hp_with_evaluator(invalid_search,{h2},[&](double){++invalid_calls;throw TPNumericalError("unexpected probe");return Result{};},200);},"searched HP accepted invalid composition");
 ck(invalid_calls==0,"searched HP probed before validating composition");
 reject([&]{solve_hp_with_evaluator(searchable,{h2},[&](double t){
   if(t<650 || std::abs(t-900)<.001)throw TPNumericalError("injected inner failure");
   return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
 },200);},"searched HP swallowed failure inside bracket");
 reject([&]{solve_hp_with_evaluator(searchable,{h2},[&](double t){
   auto v=solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});v.max_kkt_residual=1;return v;
 },200);},"searched HP accepted bad KKT");
 auto unsearchable=searchable;unsearchable.enthalpy_J=1e15;
 reject([&]{solve_hp_with_evaluator(unsearchable,{h2},[&](double t){
   if(t<650)throw TPNumericalError("injected numeric failure");
   return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
 },200);},"searched HP fabricated an absent bracket");
 reject([&]{solve_hp_with_evaluator(searchable,{h2},[&](double t){
   if(t<650 || (t>800 && t<1000))throw TPNumericalError("injected invalid region");
   return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});
 },200);},"searched HP bridged a failed probe");
 int failed_probes=0;
 reject([&]{solve_hp_with_evaluator(searchable,{h2},[&](double){++failed_probes;throw TPNumericalError("all TP probes failed");return Result{};},200);},"searched HP accepted entirely failed interval");
 ck(failed_probes>2,"searched HP did not examine unsuccessful interval");
 // Fuel-rich methane/oxygen now has a verified TP state at 1000 K, so the
 // full requested HP interval can be used without reporting skipped probes.
 const std::vector<std::string> methane_args={"--pressure-pa","100000","--enthalpy-j","0","--t-min","1000","--t-max","4000","--species","CH4=1","--species","O2=.5"};
 const auto methane_request=parse_command(methane_args,d);
 ck(methane_request.hp_request.search_bracket,"automatic command did not enable HP search");
 const auto methane_output=execute_command(methane_args,d);
 ck(methane_output.exit_code==0 && methane_output.snapshot,"automatic methane HP failed");
 const auto& methane=*std::get<SingleSnapshot>(methane_output.snapshot->result).hp_result;
 ck(!methane.requested_temperature_bracket_K && !methane.searched_temperature_bracket_K,"methane HP reported an unused search interval");
 ck(std::none_of(methane.warnings.begin(),methane.warnings.end(),[](const std::string& w){return w.find("TP probe at 1000")!=std::string::npos;}),"methane HP reported a successful probe as failed");
 auto reference_request=methane_request.hp_request;reference_request.minimum_K=1468.75;reference_request.search_bracket=false;
 const auto methane_reference=solve_hp(reference_request,d);
 near(methane.tp_result.temperature_K,methane_reference.tp_result.temperature_K,.001,"methane HP searched temperature");
 ck(std::abs(methane.enthalpy_residual_J)<=1.00001e-8*methane.energy_scale_J && methane.tp_result.max_kkt_residual<=1e-8,"methane HP energy or KKT");
 for(size_t i=0;i<element_count;++i)ck(std::abs(methane.tp_result.element_residuals_mol[i])<=1e-9*std::max(methane_request.hp_request.element_moles[i],1e-12),"methane HP element balance");
 for(const auto& item:methane.tp_result.amounts) {
   const auto it=std::find_if(methane_reference.tp_result.amounts.begin(),methane_reference.tp_result.amounts.end(),[&](const Amount& a){return a.name==item.name;});
   ck(it!=methane_reference.tp_result.amounts.end(),"methane HP reference species missing");
   near(item.moles,it->moles,1e-5*std::max(item.moles,1e-8),"methane HP searched composition");
 }
 auto strict_methane=methane_request.hp_request;strict_methane.search_bracket=false;
 const auto strict_result=solve_hp(strict_methane,d);
 near(strict_result.tp_result.temperature_K,methane.tp_result.temperature_K,.001,"strict HP full-interval temperature");
 std::string explicit_names;for(const auto& name:strict_methane.candidates){if(!explicit_names.empty())explicit_names+=',';explicit_names+=name;}
 auto explicit_methane_args=methane_args;explicit_methane_args.insert(explicit_methane_args.end(),{"--candidates",explicit_names});
 ck(!parse_command(explicit_methane_args,d).hp_request.search_bracket,"explicit command enabled HP search");
 const auto explicit_methane=execute_command(explicit_methane_args,d);
 ck(explicit_methane.exit_code==0 && explicit_methane.snapshot,"explicit HP full-interval calculation failed");
 auto methane_series_args=methane_args;methane_series_args.erase(methane_series_args.begin(),methane_series_args.begin()+2);methane_series_args.insert(methane_series_args.end(),{"--series-axis","hp-pressure","--series-start","100000","--series-end","110000","--series-count","2"});
 const auto methane_series=execute_command(methane_series_args,d);
 ck(methane_series.exit_code==0 && methane_series.snapshot,"automatic methane HP series failed");
 const auto& series_points=std::get<AnalysisSnapshot>(methane_series.snapshot->result).result.points;
 ck(series_points.size()==2 && series_points[0].hp_result && series_points[1].hp_result,"automatic HP series failed");
 ck(!series_points[0].hp_result->requested_temperature_bracket_K,"automatic HP series reported an unused search interval");
 // Cantera 3.2 VCS TP references with the same pinned NASA9 records and
 // near-zero condensed volume. ASTRA EXAMPLE4 input excludes unknown Pr0.
 const auto ex4=parse_dos("<Step<Prfull>I=-322,P=10,20,50.01,[Mg]=5,[C]=6,[Cl]=6;");
 DosOptions ex4_options;ex4_options.t_min=1000;ex4_options.t_max=4000;
 const auto ex4_result=execute_dos(ex4,ex4_options,d);
 ck(ex4_result.status=="complete" && ex4_result.points.size()==3,"EXAMPLE4 full-interval HP series");
 const auto ex4_report=dos_report(ex4_result);
 ck(ex4_report.find("Проверенный подынтервал поиска температуры, K = [")==std::string::npos,
    "DOS report added an unused HP search interval");
 const double expected_T[]={2541.189909,2868.886399,3005.619347};
 const double expected_liquid[]={1.1839655200513566,3.567056179100022,4.588352544063721};
 for(size_t i=0;i<3;i++) {
   ck(ex4_result.points[i].output.has_value(),"EXAMPLE4 missing result");
   const auto& snapshot=std::get<SingleSnapshot>(ex4_result.points[i].output->snapshot->result);
   ck(snapshot.hp_result.has_value(),"EXAMPLE4 missing HP result");const auto& hp=*snapshot.hp_result;
   near(hp.tp_result.temperature_K,expected_T[i],.001,"EXAMPLE4 temperature versus Cantera");
   ck(!hp.requested_temperature_bracket_K && !hp.searched_temperature_bracket_K,
      "EXAMPLE4 cold condensate should allow full-interval HP");
   ck(std::abs(hp.enthalpy_residual_J)<=1.00001e-8*hp.energy_scale_J && hp.tp_result.max_kkt_residual<=1e-8,"EXAMPLE4 energy and KKT");
   for(const auto symbol:{"C","Mg","Cl"}) {
      const auto e=*element_index(symbol);ck(std::abs(hp.tp_result.element_residuals_mol[e])<=1e-9*ex4.elements[e],"EXAMPLE4 element balance");
   }
   double pos=0,neg=0,liquid=-1;
   for(const auto& a:hp.tp_result.amounts){if(a.charge>0)pos+=a.moles*a.charge;if(a.charge<0)neg-=a.moles*a.charge;if(a.name=="MgCl2(L)")liquid=a.moles;}
   ck(pos>0 && neg>0 && std::abs(pos-neg)<=1e-9*std::max(pos,neg),"EXAMPLE4 neutrality");
   near(liquid,expected_liquid[i],1e-5,"EXAMPLE4 liquid versus Cantera");
 }
 reject([&]{solve_hp(synth,{gap});},"NASA gap accepted");
 auto jump=h2; auto hi=one;hi.minimum_K=800; hi.coefficients[7]=100; auto lo=one;lo.maximum_K=800;jump.intervals={lo,hi};
 reject([&]{solve_hp(synth,{jump});},"NASA jump accepted");
 auto jump_lower=synth;jump_lower.minimum_K=800;
 jump_lower.enthalpy_J=solve(Request{900,100000,{0,2,0,0},{"H2"}},{jump}).properties.enthalpy_J;
 near(solve_hp(jump_lower,{jump}).tp_result.temperature_K,900,0.001,"HP uses upper interval at lower bracket boundary");
 auto jump_end=jump_lower;jump_end.minimum_K=500;jump_end.maximum_K=800;
 reject([&]{solve_hp(jump_end,{jump});},"HP accepted discontinuity at upper boundary");
 auto jump_inside=jump_lower;jump_inside.minimum_K=std::nextafter(800.0,0.0);
 reject([&]{solve_hp(jump_inside,{jump});},"HP accepted discontinuity immediately inside bracket");
 auto reversed=jump;std::reverse(reversed.intervals.begin(),reversed.intervals.end());
 reject([&]{solve_hp(jump_lower,{reversed});},"HP accepted lower polynomial selected at bracket start");
 auto reversed_end=jump_end;
 reversed_end.enthalpy_J=solve(Request{750,100000,{0,2,0,0},{"H2"}},{reversed}).properties.enthalpy_J;
 near(solve_hp(reversed_end,{reversed}).tp_result.temperature_K,750,0.001,"HP uses lower interval at upper boundary");
 reject([&]{solve_hp(synth,{reversed});},"HP accepted reversed interval discontinuity inside bracket");
 auto entropy_jump=jump;entropy_jump.intervals[1].coefficients[7]=0;entropy_jump.intervals[1].coefficients[8]=100;
 reject([&]{solve_hp(jump_end,{entropy_jump});},"HP accepted entropy jump at upper boundary");
 std::reverse(entropy_jump.intervals.begin(),entropy_jump.intervals.end());
 near(solve_hp(reversed_end,{entropy_jump}).tp_result.temperature_K,750,0.001,"HP lower interval entropy at upper boundary");
 auto plateau=h2; Interval first{500,800,{}}; Interval second{800,1200,{}}; second.coefficients[2]=1;second.coefficients[7]=-800;second.coefficients[8]=-std::log(800.0);plateau.intervals={first,second};
 auto amb=synth;amb.enthalpy_J=0; reject([&]{solve_hp(amb,{plateau});},"endpoint plateau accepted");
 auto interior=h2; Interval left{500,700,{}}, flat{700,1000,{}}, right{1000,1200,{}};
 left.coefficients[2]=1;left.coefficients[7]=-700;left.coefficients[8]=-std::log(700.0);
 right.coefficients[2]=1;right.coefficients[7]=-1000;right.coefficients[8]=-std::log(1000.0);
 interior.intervals={left,flat,right};reject([&]{solve_hp(amb,{interior});},"interior plateau accepted");
 reject([&]{solve_hp_with_evaluator(synth,{h2},[](double){throw std::runtime_error("injected TP failure");return Result{};},20);},"TP failure swallowed");
 reject([&]{solve_hp_with_evaluator(synth,{h2},[&](double t){return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});},1);},"iteration limit ignored");
 reject([&]{solve_hp_with_evaluator(synth,{h2},[&](double t){ auto v=solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});v.properties.enthalpy_J=26190.557247182704;return v;},200);},"constant enthalpy accepted");
 reject([&]{solve_hp_with_evaluator(synth,{h2},[&](double t){auto v=solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});v.properties.enthalpy_J=26190.557247182704+(t<850?-1000:1000);return v;},200);},"jump without root accepted");
 auto req=water;req.enthalpy_provenance="user_table_unverified";req.warnings={"x"};auto warn=solve_hp(req,d); ck(warn.warnings.size()>1,"required warning missing");
 bool disclosed=false;for(const auto& w:warn.warnings)if(w.find("conditions")!=std::string::npos && w.find("NASA")!=std::string::npos && w.find("unverified")!=std::string::npos)disclosed=true;ck(disclosed,"warning lacks conditions and NASA");
 {
  // User-entered enthalpies are illustrative inputs, not validated physical data.
  const double fm=0.00403176, om=0.0319988, fh=-100.0, oh=25.0;
  auto fuel=fuel_request("H2",fm,fh,"O2",om,oh,0.101325,2500,3500,{"H2","O2","H","O","OH","H2O"});
  near(fuel.hp_request.element_moles[0],0,0,"fuel carbon");
  near(fuel.hp_request.element_moles[1],4,1e-12,"fuel hydrogen balance");
  near(fuel.hp_request.element_moles[2],2,1e-12,"fuel oxygen balance");
  near(fuel.hp_request.enthalpy_J,(fm*fh+om*oh)*1000,1e-12,"fuel input enthalpy");
  ck(fuel.hp_request.enthalpy_provenance=="user_direct","fuel provenance not accepted direct input");
  ck(!fuel.hp_request.warnings.empty(),"fuel input warning missing");
  auto result=execute_single(fuel,d);
  ck(result.exit_code==0 && result.snapshot.has_value(),"fuel execution failed");
  const auto& single=std::get<SingleSnapshot>(result.snapshot->result);
  ck(single.hp_result.has_value(),"fuel HP result missing");
  const auto& hp=*single.hp_result;
  near(hp.target_enthalpy_J,(fm*fh+om*oh)*1000,1e-12,"fuel result enthalpy");
  ck(hp.enthalpy_provenance=="user_direct","fuel output provenance changed");
  ck(std::abs(hp.enthalpy_residual_J)<=1.00001e-8*hp.energy_scale_J,"fuel energy residual");
  for(double residual:hp.tp_result.element_residuals_mol)ck(std::abs(residual)<1e-7,"fuel element residual");
  const auto& input_warning=fuel.hp_request.warnings.front();
  ck(input_warning.find("source")!=std::string::npos && input_warning.find("temperature")!=std::string::npos && input_warning.find("phase")!=std::string::npos && input_warning.find("reference")!=std::string::npos && input_warning.find("unverified")!=std::string::npos,"fuel warning incomplete");
  ck(std::find(hp.warnings.begin(),hp.warnings.end(),input_warning)!=hp.warnings.end(),"fuel HP warning lost");
  ck(std::find(result.snapshot->warnings.begin(),result.snapshot->warnings.end(),input_warning)!=result.snapshot->warnings.end(),"fuel snapshot warning lost");
  ck(command_report(result).find(input_warning)!=std::string::npos,"fuel report warning lost");
  auto bad=fuel;bad.hp_request.enthalpy_provenance="user_formula_enthalpy_unverified";
  reject([&]{execute_single(bad,d);},"unsupported fuel provenance accepted");
  ck(bad.hp_request.warnings.front()==input_warning,"failed fuel request warning lost");
 }
 const std::pair<const char*,double> entries[]={{"O2",-398300},{"HNO3",-2756000},{"N2O4",-212500},{"RG-1",-1810000},{"T-1",-1958100},{"RP-1",-1750000},{"SINTIN",980000},{"ETHANOL",-6496000},{"UDMH",842000},{"H2",-4353900},{"CH4",-5439000},{"NH3",-4185000}};
 for(auto e:entries)near(mass_input({{e.first,1}},true,false).enthalpy_J,e.second,1e-6,"user table enthalpy");
 auto acid=mass_input({{"HNO3_70_N2O4_30",1}},true,true);near(acid.enthalpy_J,-1992950,1e-6,"acid enthalpy");near(acid.element_moles[1],11.1088470222894,1e-10,"acid hydrogen");near(acid.element_moles[2],46.3684599678693,1e-10,"acid oxygen");near(acid.element_moles[3],17.6298064727899,1e-10,"acid nitrogen");ck(acid.warnings.size()>=2,"acid warning missing");
 reject([&]{mass_input({{"HNO3_70_N2O4_30",1}},true,false);},"acid opt in missing");reject([&]{mass_input({{"N2O",1}},true,false);},"N2O enthalpy invented");
 for(double v:{0.,-1.,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),std::numeric_limits<double>::max()}) reject([&]{mass_input({{"O2",v}},true,false);},"invalid mass accepted");
 reject([&]{mass_input({{"unknown",1}},true,false);},"unknown mass accepted");
 reject([&]{parse_command({"--temperature","2500","--pressure-pa","100000","--enthalpy-j","0","--t-min","1000","--t-max","3500","--species","H2=1","--candidates","H2"},d);},"TP+HP accepted");
 reject([&]{parse_command({"--pressure-pa","100000","--enthalpy-j","0","--use-user-enthalpies","--t-min","1000","--t-max","3500","--mass","H2=1","--candidates","H2"},d);},"duplicate enthalpy sources accepted");
 reject([&]{parse_command({"--pressure-pa","100000","--use-user-enthalpies","--t-min","1000","--t-max","3500","--species","H2=1","--mass","O2=1","--candidates","H2,O2"},d);},"mixed composition with table H accepted");
 auto rg=mass_input({{"RG-1",1}},false,false);near(rg.element_moles[0]/rg.element_moles[1],12.3/23.9,1e-14,"RG-1 formula");
 auto t1=mass_input({{"T-1",1}},false,false);near(t1.element_moles[0]/t1.element_moles[1],7.21/13.29,1e-14,"T-1 formula");
 auto rp=mass_input({{"RP-1",1}},false,false);near(rp.element_moles[0]/rp.element_moles[1],11.7/22.8,1e-14,"RP-1 formula");
 reject([&]{parse_command({"--pressure-pa","100000","--use-user-enthalpies","--assume-additive-acid","--t-min","1000","--t-max","3500","--mass","O2=1","--candidates","O2"},d);},"acid option without mixture accepted");
 for(const auto& streams:std::vector<std::vector<MassInput>>{{{"HNO3",1.75},{"N2O4",.75}},{{"N2O4",.75},{"HNO3",1.75}},{{"HNO3",1},{"N2O4",.75},{"HNO3",.75}}}) {
   auto m=mass_input(streams,true,false);near(m.enthalpy_J,-4982375,1e-6,"separate acid H");bool premix=false;for(const auto& w:m.warnings)if(w.find("premixing")!=std::string::npos)premix=true;ck(premix,"separate acid premix warning missing");ck(m.components.size()==streams.size(),"stream count lost");
 }
 auto mixed=parse_command({"--temperature","2500","--pressure-pa","100000","--mass","H2=1","--mass","H2=2","--element","H=1","--species","O2=1","--candidates","H2,O2,H2O"},d);
 ck(mixed.has_mass && mixed.mass.components.size()==2,"repeated mass lost");near(mixed.mass.components[0].mass_kg,1,0,"first mass");near(mixed.mass.components[1].mass_kg,2,0,"second mass");
 near(mixed.tp.element_moles[1],mixed.mass.element_moles[1]+1,1e-10,"mass versus input H");near(mixed.tp.element_moles[2],mixed.mass.element_moles[2]+2,1e-10,"mass versus input O");
 auto mj=command_result(mixed,d);ck(mj.find("\"mass_unit\":\"kg\"")!=std::string::npos,"mass unit missing");ck(mj.find("\"element_amount_unit\":\"mol_atoms\"")!=std::string::npos,"atom unit missing");
 ck(mj.find("\"component\":\"H2\",\"mass_kg\":1,\"phase\":\"unknown\",\"user_enthalpy_phase\":null")!=std::string::npos,"input phase metadata wrong");
 ck(mj.find("\"elemental_formula\":{\"C\":0,\"H\":2,\"O\":0,\"N\":0}")!=std::string::npos,"H2 formula metadata missing");
 ck(mj.find("\"mass_element_moles\":")!=std::string::npos && mj.find("\"input_element_moles\":")!=std::string::npos && mj.find("NASA CEA thermo-subset.inp")!=std::string::npos,"balance provenance missing");
 near(json_atom(mj,"mass_element_moles",'H'),3*1000/2.01588*2,1e-9,"TP JSON mass H");near(json_atom(mj,"input_element_moles",'H'),3*1000/2.01588*2+1,1e-9,"TP JSON input H");near(json_atom(mj,"input_element_moles",'O'),2,1e-12,"TP JSON input O");
 auto named=parse_command({"--pressure-pa","1000000","--use-user-enthalpies","--assume-additive-acid","--t-min","1000","--t-max","3500","--mass","RG-1=1","--mass","HNO3_70_N2O4_30=2.5","--candidates","H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4"},d);
 auto nj=command_result(named,d);ck(nj.find("\"component\":\"HNO3\",\"mass_fraction\":0.7")!=std::string::npos && nj.find("\"component\":\"N2O4\",\"mass_fraction\":0.3")!=std::string::npos,"acid mixture fractions missing");ck(nj.find("heat of mixing is unknown")!=std::string::npos,"acid mixing warning missing");
 auto acidpos=nj.find("\"component\":\"HNO3_70_N2O4_30\"");ck(acidpos!=std::string::npos,"named acid missing");auto acidend=nj.find("\"mixture_mass_fractions\":",acidpos);auto acidmeta=nj.substr(acidpos,acidend-acidpos);ck(acidmeta.find("\"composition_source\":\"User-supplied")!=std::string::npos && acidmeta.find("unverified")!=std::string::npos && acidmeta.find("\"elemental_formula\":null")!=std::string::npos,"acid composition provenance wrong");
 auto streams=parse_command({"--pressure-pa","1000000","--use-user-enthalpies","--t-min","1000","--t-max","3500","--mass","RG-1=1","--mass","HNO3=1.75","--mass","N2O4=0.75","--candidates","H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4"},d);
 auto sj=command_result(streams,d);auto smass=sj.find("\"mass_input\":{");ck(smass!=std::string::npos,"separate stream mass missing");auto hpwarnings=json_warnings(sj,0,smass), masswarnings=json_warnings(sj,smass,sj.size());ck(hpwarnings.find("heat of premixing is not included")!=std::string::npos,"HP premix warning missing");ck(masswarnings.find("heat of premixing is not included")!=std::string::npos,"mass premix warning missing");ck(sj.find("\"component\":\"HNO3\",\"mass_kg\":1.75")!=std::string::npos && sj.find("\"component\":\"N2O4\",\"mass_kg\":0.75")!=std::string::npos,"separate stream metadata missing");
 auto direct_mix=parse_command({"--pressure-pa","101325","--enthalpy-j","0","--t-min","2500","--t-max","3500","--mass","H2=0.00403176","--species","O2=1","--element","H=0.1","--candidates","H2,O2,H,O,OH,H2O"},d);auto dmj=command_result(direct_mix,d);
 near(direct_mix.mass.element_moles[1],4,1e-12,"HP mass balance");near(direct_mix.tp.element_moles[1],4.1,1e-12,"HP total H");near(direct_mix.tp.element_moles[2],2,1e-12,"HP total O");ck(dmj.find("\"mass_element_moles\":")!=std::string::npos && dmj.find("\"input_element_moles\":")!=std::string::npos,"HP mass balance JSON missing");
 near(json_atom(dmj,"mass_element_moles",'H'),4,1e-12,"HP JSON mass H");near(json_atom(dmj,"input_element_moles",'H'),4.1,1e-12,"HP JSON total H");near(json_atom(dmj,"mass_element_moles",'O'),0,0,"HP JSON mass O");near(json_atom(dmj,"input_element_moles",'O'),2,1e-12,"HP JSON total O");
 auto no_mass=parse_command({"--pressure-pa","101325","--enthalpy-j","-1.824075255979369e-5","--t-min","2500","--t-max","3500","--species","H2=2","--species","O2=1","--candidates","H2,O2,H,O,OH,H2O"},d);auto no_mass_json=command_result(no_mass,d);ck(no_mass_json.find("\"mass_input\"")==std::string::npos,"HP without mass contains mass input");for(const char* key:{"\"tp_result\"","\"target_enthalpy_J\"","\"enthalpy_residual_J\"","\"energy_scale_J\"","\"temperature_bracket_K\"","\"hp_iterations\"","\"enthalpy_provenance\"","\"warnings\""})ck(no_mass_json.find(key)!=std::string::npos,"HP legacy key missing");
 for(const std::string name:{"O2","H2","CH4"}) {
   auto tp=parse_command({"--temperature","2500","--pressure-pa","100000","--mass",name+"=0.01","--candidates",name},d);auto tj=command_result(tp,d);
   ck(tj.find("\"component\":\""+name+"\",\"mass_kg\":0.01,\"phase\":\"unknown\",\"user_enthalpy_phase\":null")!=std::string::npos,"TP input phase falsely assigned");
   auto direct=parse_command({"--pressure-pa","100000","--enthalpy-j","0","--t-min","2000","--t-max","3000","--mass",name+"=0.01","--candidates",name},d);
   direct.hp_request.enthalpy_J=solve(tp.tp,d).properties.enthalpy_J;auto dj=command_result(direct,d);
   ck(dj.find("\"component\":\""+name+"\",\"mass_kg\":0.01,\"phase\":\"unknown\",\"user_enthalpy_phase\":null")!=std::string::npos,"direct HP input phase falsely assigned");
   auto table=parse_command({"--pressure-pa","1000000","--use-user-enthalpies","--assume-additive-acid","--t-min","1000","--t-max","3500","--mass","RG-1=1","--mass","HNO3_70_N2O4_30=2.5","--mass",name+"=0.01","--candidates","H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4"},d);
   auto uj=command_result(table,d);ck(uj.find("\"component\":\""+name+"\",\"mass_kg\":0.01,\"phase\":\"unknown\",\"user_enthalpy_phase\":\"liquid\"")!=std::string::npos,"table enthalpy phase missing");
 }
 std::cout<<"HP, NASA9, mass, warnings and errors: PASS\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
