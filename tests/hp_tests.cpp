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
 HPRequest water{101325,-1.824075255979369e-5,2500,3500,{0,4,2,0},{"H2","O2","H","O","OH","H2O"},"user_direct",{}};
 for(double scale:{1e-10,1.0,1e6}) { auto r=water; for(auto& x:r.element_moles)x*=scale; r.enthalpy_J*=scale; auto x=solve_hp(r,d); near(x.tp_result.temperature_K,3074.5311798798216,0.1,"Cantera HP"); ck(std::abs(x.enthalpy_residual_J)<=1.00001e-8*x.energy_scale_J,"water energy residual"); ck(x.tp_result.max_kkt_residual<=1e-8,"water KKT"); }
 auto endpoint=HPRequest{100000,3.5*gas_constant*500,500,1200,{0,2,0,0},{"H2"},"user_direct",{}};
 near(solve_hp(endpoint,{h2}).tp_result.temperature_K,500,1e-8,"endpoint");
 auto invalid=water; invalid.minimum_K=-1; reject([&]{solve_hp(invalid,d);},"negative bracket accepted"); invalid=water;invalid.maximum_K=invalid.minimum_K; reject([&]{solve_hp(invalid,d);},"empty bracket accepted");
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
 reject([&]{solve_hp_with_evaluator(synth,{h2},[](double){throw std::runtime_error("injected TP failure");return Result{};},20);},"TP failure swallowed");
 reject([&]{solve_hp_with_evaluator(synth,{h2},[&](double t){return solve(Request{t,100000,{0,2,0,0},{"H2"}},{h2});},1);},"iteration limit ignored");
 auto req=water;req.enthalpy_provenance="user_table_unverified";req.warnings={"x"};auto warn=solve_hp(req,d); ck(warn.warnings.size()>1,"required warning missing");
 const std::pair<const char*,double> entries[]={{"O2",-398300},{"HNO3",-2756000},{"N2O4",-212500},{"RG-1",-1810000},{"T-1",-1958100},{"RP-1",-1750000},{"SINTIN",980000},{"ETHANOL",-6496000},{"UDMH",842000},{"H2",-4353900},{"CH4",-5439000},{"NH3",-4185000}};
 for(auto e:entries)near(mass_input({{e.first,1}},true,false).enthalpy_J,e.second,1e-6,"user table enthalpy");
 auto acid=mass_input({{"HNO3_70_N2O4_30",1}},true,true);near(acid.enthalpy_J,-1992950,1e-6,"acid enthalpy");near(acid.element_moles[1],11.1088470222894,1e-10,"acid hydrogen");near(acid.element_moles[2],46.3684599678693,1e-10,"acid oxygen");near(acid.element_moles[3],17.6298064727899,1e-10,"acid nitrogen");ck(acid.warnings.size()>=2,"acid warning missing");
 reject([&]{mass_input({{"HNO3_70_N2O4_30",1}},true,false);},"acid opt in missing");reject([&]{mass_input({{"N2O",1}},true,false);},"N2O enthalpy invented");
 for(double v:{0.,-1.,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),std::numeric_limits<double>::max()}) reject([&]{mass_input({{"O2",v}},true,false);},"invalid mass accepted");
 reject([&]{mass_input({{"unknown",1}},true,false);},"unknown mass accepted");
 std::cout<<"HP, NASA9, mass, warnings and errors: PASS\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
