#include "thermo.hpp"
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
int main(){try{
 const auto& d=nasa_species();
 Interval one{500,1200,{}}; one.coefficients[2]=3.5;
 Species h2{"H2",{0,2,0,0},false,{one},false,0,"synthetic NASA9"};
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
 invalid=water;invalid.candidates.push_back("C(gr)");reject([&]{solve_hp(invalid,d);},"condensate accepted");
 invalid=water;invalid.enthalpy_J=1e15;reject([&]{solve_hp(invalid,d);},"unbracketed target accepted");
 invalid=water;invalid.minimum_K=100;reject([&]{solve_hp(invalid,d);},"outside NASA accepted");
 auto gap=h2;gap.intervals={{500,700,one.coefficients},{800,1200,one.coefficients}};
 HPRequest synth{100000,26190.557247182704,500,1200,{0,2,0,0},{"H2"},"user_direct",{}};
 reject([&]{solve_hp(synth,{gap});},"NASA gap accepted");
 auto jump=h2; auto hi=one;hi.minimum_K=800; hi.coefficients[7]=100; auto lo=one;lo.maximum_K=800;jump.intervals={lo,hi};
 reject([&]{solve_hp(synth,{jump});},"NASA jump accepted");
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
