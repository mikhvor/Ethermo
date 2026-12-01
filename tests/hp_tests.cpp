#include "thermo.hpp"
#include "command.hpp"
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
 std::cout<<"HP, NASA9, mass, warnings and errors: PASS\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
