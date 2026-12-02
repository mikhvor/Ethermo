#include "thermo.hpp"
#include "command.hpp"
#include "transport.hpp"
#include "json_test.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
#include "c1_baseline.inc"
void check(bool b, const char* m) { if (!b) throw std::runtime_error(m); }
void near(double a,double b,double tol,const char* m) { if(!std::isfinite(a)||std::abs(a-b)>tol) { std::cerr<<m<<" expected "<<b<<" got "<<a<<'\n'; throw std::runtime_error(m); } }
template<class F> void rejects(F f,const char* m) { try { f(); } catch(const std::exception&) { return; } throw std::runtime_error(m); }
std::string value(double x) { std::ostringstream out; out << std::setprecision(17) << x; return out.str(); }
double amount(const Result& r,const char* name) { for(const auto& a:r.amounts) if(a.name==name) return a.moles; throw std::runtime_error("species missing"); }
#include "transport_tests.inc"
// CH4 <=> C(gr) + 2 H2, so the graphite reduced potential is
// g_C/(RT) + 2 mu_H2/(RT) - mu_CH4/(RT).
double graphite_residual(const Result& r, const std::vector<Species>& d) {
  const double n_ch4=amount(r,"CH4"), n_h2=amount(r,"H2"), n_gas=n_ch4+n_h2;
  const double mu_ch4=nasa_properties(find_species(d,"CH4"),r.temperature_K).g_rt + std::log((n_ch4/n_gas)*(r.pressure_Pa/standard_pressure));
  const double mu_h2=nasa_properties(find_species(d,"H2"),r.temperature_K).g_rt + std::log((n_h2/n_gas)*(r.pressure_Pa/standard_pressure));
  return nasa_properties(find_species(d,"C(gr)"),r.temperature_K).g_rt + 2*mu_h2-mu_ch4;
}
int main() { try {
  transport_tests();
  // append_mass and transport_json use the same production JSON quoting helper.
  auto escape_request=parse_command({"--temperature","300","--pressure-pa","100000","--species","O2=1","--candidates","O2","--transport","strict"},nasa_species());
  escape_request.has_mass=true;
  const std::string escape_value="quote\" slash\\ newline\n tab\t control\x01";
  escape_request.mass.warnings.push_back(escape_value);
  const auto escape_json=parse(command_result(escape_request,nasa_species()));
  check(escape_json.object.at("mass_input").object.at("warnings").array.at(0).text==escape_value && escape_json.object.count("transport"),"shared JSON escaping");
  // Neither property can be computed without a 300 K H2O record. The
  // provenance contract lists records used in successful properties only.
  const auto unavailable_transport = calculate_transport(300.0,
      {{"H2O", false, 1.0}, {"O2", false, 1.0}}, TransportPairPolicy::strict);
  check(unavailable_transport.viscosity.status == "unavailable" &&
        unavailable_transport.frozen_thermal_conductivity.status == "unavailable",
        "H2O/O2 300 K should lack both transport properties");
  check(unavailable_transport.sources.empty(), "unavailable properties have unused source records");
  const auto& d=nasa_species();
  check(d.size()>=19,"NASA data incomplete");
  const auto& water=find_species(d,"H2O");
  auto w=nasa_properties(water,1000); auto w0=nasa_properties(water,298.15);
  near(w.cp_J_mol_K,41.2908010324,1e-8,"NASA H2O Cp");
  near(w.cp_J_mol_K,41.27,0.03,"NIST H2O Cp (distinct published fits)");
  near(w.s_J_mol_K,232.7,0.1,"NIST entropy");
  near((w.h_J_mol-w0.h_J_mol)/1000,26.00,0.02,"NIST enthalpy");
  near(nasa_properties(water,999.999).cp_J_mol_K,nasa_properties(water,1000.001).cp_J_mol_K,0.0001,"NASA interval continuity");
  rejects([&]{nasa_properties(water,199.0);},"T below NASA range accepted");
  Species a{"H",{0,1,0,0},false,{},true,0,"synthetic"};
  Species a2{"H2",{0,2,0,0},false,{},true,0,"synthetic"};
  Request ar{1000,100000,{0,2,0,0},{"H2","H"}}; auto analytic=solve(ar,{a2,a});
  double fraction=amount(analytic,"H")/(amount(analytic,"H")+amount(analytic,"H2"));
  near(fraction,(std::sqrt(5.)-1)/2,1e-8,"analytical dissociation");
  Request gas{2500,100000,{0,4,2,0},{"H2","O2","H","O","OH","H2O"}}; auto g=solve(gas,d);
  double total=0; for(auto x:g.amounts) { check(std::isfinite(x.moles)&&x.moles>=0,"invalid amount"); total+=x.moles; }
  const char* names[]={"H2","O2","H","O","OH","H2O"};
  const double ref[]={.0431205016603,.0156711448642,.00522977555177,.0018128934744,.0251604124618,.909005271987};
  for(int i=0;i<6;i++) near(amount(g,names[i])/total,ref[i],1e-9,"Cantera same NASA9 fraction");
  near(g.properties.enthalpy_J,-248622.79785226,0.01,"gas enthalpy");
  near(g.properties.entropy_J_per_K,569.441557493701,1e-6,"gas entropy");
  near(g.properties.gibbs_energy_J,-1672226.69158651,0.01,"gas Gibbs");
  near(g.properties.frozen_heat_capacity_J_per_K,109.583435805695,1e-6,"frozen Cp");
  near(g.properties.ideal_gas_volume_m3,.429767561942129,1e-9,"gas volume");
  check(g.max_kkt_residual<=1e-8,"KKT");
  for(auto b:g.element_residuals_mol) check(std::abs(b)<1e-9,"balance");
  Request carbon{1800,100000,{1,4,0,0},{"CH4","H2","C(gr)"}}; auto c=solve(carbon,d);
  near(amount(c,"CH4"),.001563839575053014,1e-9,"graphite CH4");
  near(amount(c,"H2"),1.996872320849894,1e-9,"graphite H2");
  near(amount(c,"C(gr)"),.9984361604249471,1e-9,"graphite phase");
  check(c.max_kkt_residual<=1e-8,"active graphite KKT");
  near(graphite_residual(c,d),0,1e-8,"active graphite reduced potential");
  Request methane_rich_hydrogen{1000,1000000,{1,24,0,0},{"CH4","H2","C(gr)"}}; auto inactive=solve(methane_rich_hydrogen,d);
  near(amount(inactive,"C(gr)"),0,1e-14,"inactive graphite");
  check(inactive.max_kkt_residual<=1e-8,"inactive graphite KKT");
  check(graphite_residual(inactive,d)>=-1e-8,"inactive graphite instability");
  Request trace{2500,100000,{0,2,1e-10,0},{"H2","O2","H2O"}}; auto tr=solve(trace,d);
  check(std::abs(tr.element_residuals_mol[2])<=1e-19,"trace oxygen relative balance");
  Request no_carbon{1800,100000,{0,2,0,0},{"H2","C(gr)"}}; auto nc=solve(no_carbon,d); check(amount(nc,"H2")>0,"zero C balance");
  auto parsed=parse_arguments({"--temperature","2500","--pressure-pa","100000","--species","H2=1","--element","H=2","--species","O2=1","--candidates","H2,O2,H2O"},d);
  near(parsed.element_moles[1],4,1e-12,"add input H"); near(parsed.element_moles[2],2,1e-12,"input O");
  // 1 kg of oxidizer: 700 g HNO3, 300 g N2O4; molecular weights in g/mol, NASA CEA.
  const double n_hno3=700.0/63.01284, n_n2o4=300.0/92.01100;
  const double h=n_hno3, n=n_hno3+2*n_n2o4, o=3*n_hno3+4*n_n2o4;
  near(h,11.108847022289426,1e-11,"mass conversion H"); near(n,17.62980647278991,1e-11,"mass conversion N"); near(o,46.36845996786925,1e-11,"mass conversion O");
  const std::string candidates="H2,O2,H,O,OH,H2O,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4";
  const std::vector<std::string> common={"--temperature","2500","--pressure-pa","100000"};
  auto species_args=common; species_args.insert(species_args.end(),{"--species","HNO3="+value(n_hno3),"--species","N2O4="+value(n_n2o4),"--candidates",candidates});
  auto element_args=common; element_args.insert(element_args.end(),{"--element","H="+value(h),"--element","N="+value(n),"--element","O="+value(o),"--candidates",candidates});
  const auto acid_species=parse_arguments(species_args,d), acid_elements=parse_arguments(element_args,d);
  for(size_t i=0;i<4;i++) near(acid_species.element_moles[i],acid_elements.element_moles[i],1e-12,"acid input balance");
  auto species_result=solve(acid_species,d), element_result=solve(acid_elements,d);
  for(const auto& item:species_result.amounts) near(item.moles,amount(element_result,item.name.c_str()),1e-9,"acid equilibrium equivalence");
  near(species_result.properties.enthalpy_J,element_result.properties.enthalpy_J,1e-6,"acid property equivalence");
  rejects([&]{solve(Request{0,100000,{0,2,0,0},{"H2"}},d);},"zero T accepted");
  rejects([&]{solve(Request{1000,-1,{0,2,0,0},{"H2"}},d);},"negative p accepted");
  rejects([&]{solve(Request{-1,100000,{0,2,0,0},{"H2"}},d);},"negative T accepted");
  rejects([&]{solve(Request{1000,0,{0,2,0,0},{"H2"}},d);},"zero p accepted");
  rejects([&]{solve(Request{1000,100000,{0,0,0,0},{"H2"}},d);},"empty accepted");
  rejects([&]{solve(Request{1000,100000,{0,1e-13,0,0},{"H2"}},d);},"tiny balance accepted");
  rejects([&]{solve(Request{1000,100000,{0,2,1,0},{"H2"}},d);},"impossible balance accepted");
  rejects([&]{solve(Request{1000,100000,{0,2,0,0},{"unknown"}},d);},"unknown candidate accepted");
  rejects([&]{parse_arguments({"--temperature","1000","--pressure-pa","1","--element","X=1","--candidates","H2"},d);},"unknown element accepted");
  rejects([&]{parse_arguments({"--temperature","1000","--pressure-pa","1","--element","H=-1","--candidates","H2"},d);},"negative amount accepted");
  // RG-001: Cantera 3.2.0 with the same NASA9 input; not an experimental result.
  const std::string grid_names="H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O";
  auto regression=parse_arguments({"--temperature","1100","--pressure-pa","100000","--species","H2=1","--species","O2=0.1","--species","CH4=5","--species","N2=1","--candidates",grid_names},d);
  const auto rg=solve(regression,d); double rg_total=0; for(const auto& item:rg.amounts) rg_total+=item.moles;
  const char* rg_names[]={"H2","CH4","N2","CO"};
  const double rg_ref[]={0.189173937148,0.648657293137,0.135131895565,0.027026174929};
  for(int i=0;i<4;i++) near(amount(rg,rg_names[i])/rg_total,rg_ref[i],1e-8,"RG-001 reference fraction");
  check(rg.max_kkt_residual<=1e-8,"RG-001 KKT");
  for(size_t e=0;e<4;e++) check(std::abs(rg.element_residuals_mol[e])<=1e-9*regression.element_moles[e],"RG-001 element balance");
  const char* names_grid[]={"H2","O2","H","O","OH","H2O","CO","CO2","CH4","N2","N","NO","NO2","NH3","N2O","C(gr)"};
  unsigned verified_baselines=0; unsigned case_num=0;
  for(const auto& item:baseline_cases) {
    ++case_num;
    try {
      auto req=parse_arguments({"--temperature",value(item.temperature),"--pressure-pa",value(item.pressure),"--species","H2="+value(item.reactants[0]),"--species","O2="+value(item.reactants[1]),"--species","CH4="+value(item.reactants[2]),"--species","N2="+value(item.reactants[3]),"--candidates",grid_names+(item.graphite?",C(gr)":"")},d);
      auto got=solve(req,d);
      check(std::isfinite(got.max_kkt_residual) && got.max_kkt_residual<=1e-8,"grid KKT");
      for(size_t e=0;e<4;e++) check(std::isfinite(got.element_residuals_mol[e]) && std::abs(got.element_residuals_mol[e])<=1e-9*req.element_moles[e],"grid element balance");
      const size_t count=item.graphite?16:15;
      check(got.amounts.size()==count,"grid candidate count");
      for(size_t i=0;i<count;i++) {
        double actual=amount(got,names_grid[i]); check(std::isfinite(actual)&&actual>=0,"grid amount invalid");
        if(item.was_success) near(actual,item.expected[i],std::max(1e-10,1e-6*std::abs(item.expected[i])),"pre-fix baseline regression");
      }
      if(item.was_success) ++verified_baselines;
    } catch(const std::exception& e) { std::cerr<<"grid case "<<case_num<<": "<<e.what()<<"\n"; throw; }
  }
  check(case_num==48 && verified_baselines==38,"grid fixture count");
  bool limit_failed=false; try { (void)solve_with_iteration_limit(regression,d,0); } catch(const std::runtime_error& e) { limit_failed=std::string(e.what()).find("Equilibrium did not converge within 0 iterations")!=std::string::npos; }
  check(limit_failed,"iteration-limit diagnostic");
  bool impossible_failed=false; try { (void)solve(Request{1000,100000,{0,2,1,0},{"H2"}},d); } catch(const std::runtime_error& e) { impossible_failed=std::string(e.what()).find("Element balance failed verification")!=std::string::npos; }
  check(impossible_failed,"impossible balance diagnostic");
  auto extreme=gas; extreme.pressure_Pa=1e-300; bool numeric_failed=false;
  try { (void)solve(extreme,d); } catch(const std::runtime_error& e) { const std::string msg=e.what(); numeric_failed=msg.find("Numerically singular equilibrium system")!=std::string::npos && msg.find("cannot resolve element balances")==std::string::npos; }
  check(numeric_failed,"numerical failure diagnostic");
  std::cout<<"48 grid cases and 38 pre-fix baselines: PASS\n";
  std::cout<<"NASA9, balance, phase, references, validation: PASS\n"; return 0;
 } catch(const std::exception& e){ std::cerr<<e.what()<<'\n'; return 1; } }
