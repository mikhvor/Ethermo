#include "ion_ideal_equilibrium.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
double amount(const Result& r,const char* n){for(const auto& a:r.amounts)if(a.name==n)return a.moles;throw std::runtime_error("species missing");}
void gas_phase_size_tests(){
 std::vector<Species> catalog{{"many_ion",{1,0,0,0},false,{},true,0,"",1},{"e-",{},false,{},true,0,"",-1}};
 IdealTPRequest req;req.temperature_K=1000;req.pressure_Pa=100000;req.element_moles={1,0,0,0};req.gas_species={"many_ion","e-"};
 for(int i=0;i<511;++i){const auto name="many_gas_"+std::to_string(i);catalog.push_back({name,{1,0,0,0},false,{},true,0,"",0});req.gas_species.push_back(name);}
 for(size_t count:{100u,101u,141u,512u}){auto q=req;q.gas_species.resize(count);const auto r=solve_ion_ideal_tp(q,catalog).result;
  check(r.amounts.size()==count && r.max_kkt_residual<1e-8 && std::abs(r.element_residuals_mol[0])<1e-9,"many ion gas balance/KKT");
  double positive=0,negative=0;for(const auto& a:r.amounts){check(a.moles>0,"many ion gas lost species");if(a.charge>0)positive+=a.moles*a.charge;if(a.charge<0)negative-=a.moles*a.charge;}
  check(positive>0 && negative>0 && std::abs(positive-negative)<1e-9*positive,"many ion gas charge");}
 bool rejected=false;try{(void)solve_ion_ideal_tp(req,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"513 ion gas species accepted");
 auto condensed=req;condensed.gas_species.resize(3);condensed.condensed_groups={std::vector<std::string>(101,"ignored")};rejected=false;
 try{(void)solve_ion_ideal_tp(condensed,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"101 ion condensed species accepted");
 auto phases=condensed;phases.condensed_groups=std::vector<std::vector<std::string>>(200,{"ignored"});rejected=false;
 try{(void)solve_ion_ideal_tp(phases,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"201 ion total phases accepted");
 auto large=req;large.gas_species.resize(512);size_t calls=0;const auto start=CalculationBudget::Clock::now();
 CalculationBudget deadline(start+std::chrono::seconds(1),[&]{return ++calls>100?start+std::chrono::seconds(2):start;});large.budget=&deadline;rejected=false;
 try{(void)solve_ion_ideal_tp(large,catalog);}catch(const CalculationCancelled& e){rejected=e.reason()==CalculationCancelled::Reason::deadline;}check(rejected && calls>100,"large ion gas deadline ignored");

 // Many gas species and an active pure condensed phase must share a valid
 // elemental and charge balance, not merely pass the input-size guard.
 std::vector<Species> mixed{{"Cgas",{1,0,0,0},false,{},true,0,"",0},
                            {"Hion",{0,1,0,0},false,{},true,0,"",1},
                            {"e-",{},false,{},true,0,"",-1},
                            {"Csolid",{1,0,0,0},true,{},true,-5,"",0}};
 IdealTPRequest m;m.temperature_K=1000;m.pressure_Pa=100000;m.element_moles={1,1,0,0};
 m.gas_species={"Cgas","Hion","e-"};m.condensed_groups={{"Csolid"}};
 for(int i=0;i<138;++i){const auto name="Hgas_"+std::to_string(i);mixed.push_back({name,{0,1,0,0},false,{},true,0,"",0});m.gas_species.push_back(name);}
 const auto two_phase=solve_ion_ideal_tp(m,mixed).result;
 check(m.gas_species.size()==141 && two_phase.amounts.size()==142,"many gas mixed phase count");
 check(amount(two_phase,"Csolid")>0 && two_phase.properties.ideal_gas_volume_m3>0,"many gas mixed phases missing");
 check(std::abs(two_phase.element_residuals_mol[0])<1e-9 && std::abs(two_phase.element_residuals_mol[1])<1e-9 && two_phase.max_kkt_residual<1e-8,"many gas mixed phase balance/KKT");
 double positive=0,negative=0;for(const auto& a:two_phase.amounts){if(a.charge>0)positive+=a.moles*a.charge;if(a.charge<0)negative-=a.moles*a.charge;}
 check(positive>0 && negative>0 && std::abs(positive-negative)<1e-9*positive,"many gas mixed phase charge");
}
void condensed_neutral_carrier_test(){
 // Y occurs only as a pure solid and a trace cation in the gas.
 // At zero potentials the Y balance derivative is of order exp(-50).
 // With the solid active and unit reduced pressure, charge balance and
 // Y(s) <-> Y+ + e- give y(Y+) = y(e-) = exp((80-100)/2).
 const std::vector<Species> data{
  {"X",{1},false,{},true,0,""},{"Y+",{0,1},false,{},true,100,"",1},
  {"e-",{},false,{},true,0,"",-1},{"Ys",{0,1},true,{},true,80,""}};
 IdealTPRequest q{1000,standard_pressure,{1,1},{"X","Y+","e-"},{{"Ys"}}};
 const double y=std::exp(-10.),ion=y/(1-2*y);
 for(int order=0;order<2;++order){
  const auto r=solve_ion_ideal_tp(q,data).result;
  check(std::abs(amount(r,"X")-1)<1e-10 && std::abs(amount(r,"Ys")-(1-ion))<1e-10,"pure Y balance");
  check(std::abs(amount(r,"Y+")-ion)<1e-9*ion && std::abs(amount(r,"e-")-ion)<1e-9*ion,"pure Y ionization");
  check(r.max_kkt_residual<1e-8,"pure Y equilibrium");
  std::reverse(q.gas_species.begin(),q.gas_species.end());
 }
}
void trial_underflow_test(){
 // At the initial potential the neutral dimer fraction is below exp(-750).
 // At equilibrium the monomer potential shifts by 100. The dimer has a
 // representable fraction y^4 exp(-650), where y is the electron fraction.
 std::vector<Species> data{
  {"X",{1},false,{},true,100,""},{"X+",{1},false,{},true,100,"",1},
  {"e-",{},false,{},true,0,"",-1},{"X2",{2},false,{},true,850,""}};
 IdealTPRequest q{400,standard_pressure,{1},{"X","X+","e-","X2"},{}};
 const auto result=solve_ion_ideal_tp(q,data).result;
 const double y=std::sqrt(2.)-1.;
 const double expected=std::pow(y,4)*std::exp(-650.)/(1-y);
 check(std::abs(amount(result,"X2")/expected-1)<1e-9 &&
       std::abs(amount(result,"X+")/amount(result,"e-")-1)<1e-9 && result.max_kkt_residual<1e-9,
       "underflow in a trial lost a representable ion gas equilibrium");
 data.back().synthetic_g_rt=990;
 bool rejected=false;
 try{(void)solve_ion_ideal_tp(q,data);}
 catch(const std::runtime_error& e){rejected=std::string(e.what())=="ion fraction unrepresentable";}
 check(rejected,"unrepresentable final gas fraction accepted");
 q.allow_negligible_traces=true;
 const auto traced=solve_ion_ideal_tp(q,data).result;
 const auto& dimer=traced.amounts.at(3);
 const double log_expected=4*std::log(y)-790-std::log(1-y);
 check(dimer.name=="X2" && dimer.trace && dimer.moles==0 && std::isfinite(dimer.log_trace_moles) &&
       std::abs(dimer.log_trace_moles-log_expected)<1e-9,"neutral dimer trace in ion gas");
 for(size_t i=0;i<3;++i)
  check(!traced.amounts.at(i).trace && traced.amounts.at(i).moles>0,"representable ion gas marked as trace");
}
void trace_charge_test(){
 // At standard pressure x(X+) x(e-)=x(X) exp(-1600). Charge balance
 // requires both carriers to have log amount -800 for one mole of X.
 std::vector<Species> data{
  {"X",{1},false,{},true,0,""},{"X+",{1},false,{},true,1600,"",1},
  {"e-",{},false,{},true,0,"",-1},{"Xs",{1},true,{},true,4,""}};
 IdealTPRequest q{400,standard_pressure,{1},{"X","X+","e-"},{{"Xs"}}};
 bool refused=false;
 try{(void)solve_ion_ideal_tp(q,data);}catch(const MXPartitionUnderflow&){refused=true;}
 check(refused,"ion trace pair allowed by default");
 q.allow_negligible_traces=true;
 const auto r=solve_ion_ideal_tp(q,data).result;
 check(r.ionized && r.amounts.at(1).charge==1 && r.amounts.at(2).charge==-1 &&
       std::abs(r.charge_residual_mol)<1e-12 && std::abs(r.element_residuals_mol[0])<1e-10 &&
       r.max_kkt_residual<1e-9,"trace ion pair balance/KKT");
 for(const auto& a:r.amounts){
  if(a.charge)check(a.trace && a.moles==0 && std::isfinite(a.log_trace_moles) &&
                    std::abs(a.log_trace_moles+800)<1e-9,"ion trace log amount");
  else check(!a.trace,"neutral carrier or condensate marked as ion trace");
 }
 check(std::abs(amount(r,"X")-1)<1e-10 && amount(r,"Xs")==0,"trace ion pair changed neutral amounts");
}
void gas_charge_tests(){
 // The positive terms sum to 9 exp(phi), the electron to exp(-phi).
 const auto mono=evaluate_neutral_gas({{{1},1,-std::log(4.)},{{1},1,-std::log(5.)},
                                       {{0},-1,0},{{1},0,0}},{0.});
 check(std::abs(mono.potential+std::log(3.))<1e-12 && std::abs(mono.log_z-std::log(7.))<1e-12,
       "monovalent charge potential and partition");
 check(std::abs(std::exp(mono.log_fractions.at(2))-3./7)<1e-12,"monovalent electron fraction");
 // All four ions have the same weight at phi=skew, even when
 // their initial weights would overflow or underflow in linear units.
 for(double shift:{-700.,0.,700.})for(double skew:{-690.,-1e-12,0.,1e-12,690.}) {
  std::vector<IonGasMember> members{{{1},1,shift+skew},{{3},1,shift+skew},
                                   {{2},-1,shift-skew},{{0},-1,shift-skew}};
  for(int order=0;order<2;++order) {
   const auto q=evaluate_neutral_gas(members,{0.});
   check(std::abs(q.potential-skew)<1e-12 && std::abs(q.log_z+shift-std::log(4.))<1e-12,
         "shifted monovalent gas potential");
   check(std::abs(q.mean_atoms.at(0)-1.5)<1e-12 && std::abs(q.covariance.at(0).at(0)-1)<1e-12,
         "shifted monovalent gas derivatives");
   for(double logx:q.log_fractions)check(std::abs(logx+std::log(4.))<1e-12,"shifted ion fraction");
   std::reverse(members.begin(),members.end());
  }
 }
 // 2 exp(2 phi) = exp(-phi) needs the general charge solver.
 const auto mixed=evaluate_neutral_gas({{{1},2,0},{{0},-1,0}},{0.});
 check(std::abs(mixed.potential+std::log(2.)/3)<1e-12 &&
       std::abs(std::exp(mixed.log_fractions.at(1))-2./3)<1e-12,"multivalent charge balance");
}
void projected_solution_test(){
 // XY overwhelms the initial vapor. At equilibrium phi=log(2), and
 // W- and the electron each balance half the Z+ charge.
 const double g=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,10,""},{"Y",{0,1},false,{},true,10,""},
  {"Z",{0,0,1},false,{},true,std::log(8.),""},{"W",{0,0,0,1},false,{},true,std::log(8.),""},
  {"A",{0,0,0,0,1},false,{},true,std::log(4.),""},{"XY",{1,1},false,{},true,std::log(4.)-70,""},
  {"Z+",{0,0,1},false,{},true,std::log(16.),"",1},{"W-",{0,0,0,1},false,{},true,std::log(8.),"",-1},
  {"e-",{},false,{},true,std::log(8.),"",-1},
  {"Xs",{1},true,{},true,-35,""},{"Zs",{0,0,1},true,{},true,g,""},{"Ws",{0,0,0,1},true,{},true,g,""}};
 IdealTPRequest q{850,standard_pressure,{2,1,2,1.75,1},{"X","Y","Z","W","A","XY","Z+","W-","e-"},
                  {{"Zs","Ws"},{"Xs"}}};
 const auto result=solve_ion_ideal_tp(q,data);
 check(result.phase_indices==std::vector<size_t>{0,0,0,0,0,0,0,0,0,1,1,2} && result.result.ionized &&
       result.result.max_kkt_residual<1e-9 && std::abs(result.result.charge_residual_mol)<1e-12,
       "ionized projected solution identity or balance");
 const std::vector<double> expected{4*std::exp(-45.),4*std::exp(-45.),.5,.5,1,1,.5,.25,.25,1,1,1};
 for(size_t i=0;i<expected.size();++i)
  check(std::abs(result.result.amounts.at(i).moles/expected[i]-1)<1e-9,"ionized projected solution amount");
 data.push_back({"Xs2",{1},true,{},true,-35+5e-9,""});
 q.condensed_groups.push_back({"Xs2"});
 bool singular=false;
 try{(void)solve_ion_ideal_tp(q,data);}catch(const TPSingularError&){singular=true;}
 check(singular,"uncertain phase accepted after an ionized projected start");
}
int main(){try{
 condensed_neutral_carrier_test();
 trial_underflow_test();
 trace_charge_test();
 gas_charge_tests();
 gas_phase_size_tests();
 projected_solution_test();
 std::vector<Species> d{{"Cgas",{1,0,0,0},false,{},true,0,"",0},{"Cion",{1,0,0,0},false,{},true,0,"",1},{"e-",{},false,{},true,0,"",-1},{"Ca",{1,0,0,0},true,{},true,-5,"",0},{"Cb",{1,0,0,0},true,{},true,-5,"",0}};
 IdealTPRequest q{1000,100000,{1,0,0,0},{"Cgas","Cion","e-"},{}};
 auto g=solve_ion_ideal_tp(q,d).result;const double y=std::sqrt(2.)-1.;const double gas=1/(1-y);
 check(std::abs(amount(g,"Cion")-gas*y)<1e-8,"analytical ion amount");
 check(std::abs(amount(g,"Cion")-amount(g,"e-"))<1e-12,"charge balance");
 check(g.ionized && g.properties.ideal_gas_volume_m3>0,"ion gas properties");
 auto trace_data=d;trace_data[1].synthetic_g_rt=690;
 const auto trace=solve_ion_ideal_tp(q,trace_data).result;
 check(amount(trace,"Cion")>1e-151 && amount(trace,"Cion")<1e-149,"trace ion was lost");
 check(std::abs(amount(trace,"Cion")/amount(trace,"e-")-1)<1e-9,"trace ion charge failed");
 auto missing=q;missing.gas_species={"Cgas","Cion"};bool refused=false;
 try{(void)solve_ion_ideal_tp(missing,d);}catch(const std::exception&){refused=true;}check(refused,"missing electron accepted");
 for(int defect=0;defect<3;++defect){
  auto bad=d;
  if(defect==0)bad[2].atoms[0]=1;
  if(defect==1)bad[2].charge=0;
  if(defect==2)bad[2].condensed=true;
  bool invalid_electron=false;
  try{(void)solve_ion_ideal_tp(q,bad);}catch(const std::invalid_argument& e){invalid_electron=std::string(e.what()).find("electron")!=std::string::npos;}
  check(invalid_electron,"invalid electron record not explicitly rejected");
 }
 auto invalid=d;invalid[3].charge=1;auto charged=q;charged.condensed_groups={{"Ca"}};refused=false;
 try{(void)solve_ion_ideal_tp(charged,invalid);}catch(const std::exception&){refused=true;}check(refused,"charged condensate accepted");
 auto elements=d;
 elements.push_back({"Ngas",{0,0,0,1},false,{},true,0,"",0});
 elements.push_back({"Nion",{0,0,0,1},false,{},true,0,"",1});
 IdealTPRequest unequal{1000,100000,{1,0,0,1e-8},{"Cgas","Cion","Ngas","Nion","e-"},{}};
 try {
  const auto state=solve_ion_ideal_tp(unequal,elements).result;
  check(std::abs(state.element_residuals_mol[0])<1e-9 && std::abs(state.element_residuals_mol[3])<1e-17,"unequal element balance");
  double positive=0,negative=0;
  for(const auto& a:state.amounts){if(a.charge>0)positive+=a.moles*a.charge;else negative-=a.moles*a.charge;}
  check(positive>0 && negative>0 && std::abs(positive-negative)<1e-9*std::max(positive,negative),"unequal element charge balance");
 } catch(const TPNumericalError&) { /* Explicit numerical refusal is not a success. */ }
 auto extreme=unequal;extreme.element_moles[3]=1e-13;refused=false;
 try{(void)solve_ion_ideal_tp(extreme,elements);}catch(const std::exception&){refused=true;}check(refused,"unrepresentable element ratio accepted");
 auto absent=unequal;absent.gas_species={"Cgas","Cion","e-"};refused=false;
 try{(void)solve_ion_ideal_tp(absent,elements);}catch(const std::exception&){refused=true;}check(refused,"missing element carrier accepted");
 auto no_gas=q;no_gas.gas_species.clear();no_gas.condensed_groups={{"Ca"}};refused=false;
 try{(void)solve_ion_ideal_tp(no_gas,d);}catch(const std::exception&){refused=true;}check(refused,"missing gas candidates accepted");
 CalculationBudget budget;budget.cancel();auto stopped=q;stopped.budget=&budget;bool cancelled=false;
 try{(void)solve_ion_ideal_tp(stopped,d);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation ignored");
 q.condensed_groups={{"Ca","Cb"}};auto solid=solve_ion_ideal_tp(q,d).result;
 check(amount(solid,"Cgas")==0 && amount(solid,"Cion")==0 && amount(solid,"e-")==0,"gas absent");
 check(std::abs(amount(solid,"Ca")-.5)<1e-8 && std::abs(amount(solid,"Cb")-.5)<1e-8,"condensed mixing");
 const auto& nasa=nasa_species();
 struct Ref{double temperature,pressure,gas,liquid,charge;};
 for(const auto& ref:std::vector<Ref>{{1300,450000,1.4526623215,.3640161910,4.37105709e-8},{1600,2113489.04,1.0583879241,.7658829112,7.67145e-7},{1800,4216965.03,1.1088443547,.6896897509,3.55956e-6}}) {
  IdealTPRequest input;input.temperature_K=ref.temperature;input.pressure_Pa=ref.pressure;
  input.element_moles[*element_index("K")]=1;input.element_moles[*element_index("Na")]=1;
  input.gas_species={"K","Na","K2","Na2","KNa","K+","Na+","K-","Na-","K2+","e-"};
  input.condensed_groups={{"K(L)","Na(L)"}};
  const auto actual=solve_ion_ideal_tp(input,nasa).result;double gas_total=0,liquid_total=0,positive=0,negative=0;
  for(const auto& a:actual.amounts){if(a.condensed)liquid_total+=a.moles;else gas_total+=a.moles;if(a.charge>0)positive+=a.moles*a.charge;else negative-=a.moles*a.charge;}
  check(std::abs(gas_total-ref.gas)<1e-5 && std::abs(liquid_total-ref.liquid)<1e-5,"NASA gas/solution mismatch");
  check(std::abs(positive-negative)<1e-9*positive && std::abs(positive/ref.charge-1)<1e-4,"NASA ion charge mismatch");
  if(ref.temperature==1300) {
   const std::vector<std::pair<const char*,double>> exact={{"K",.7138179129058956},{"Na",.5555229101762911},{"K2",.027966895173241902},{"Na2",.056442360072518266},{"KNa",.0989122142292597},{"K(L)",.13133598814710615},{"Na(L)",.23268013562175524},{"K+",9.883658633853157e-9},{"K-",1.6846126718535976e-8},{"K2+",3.382073470153915e-8},{"Na+",6.178873458187998e-12},{"Na-",1.9821478559270788e-8},{"e-",7.042966931043612e-9}};
   for(const auto& item:exact)check(std::abs(amount(actual,item.first)/item.second-1)<2e-6,"NASA root component mismatch");
   check(std::abs(actual.properties.enthalpy_J-193366.13503137842)<1e-3,"NASA root enthalpy mismatch");
   check(std::abs(actual.properties.entropy_J_per_K-329.71710168758165)<1e-6,"NASA root entropy mismatch");
   check(std::abs(actual.properties.gibbs_energy_J+235266.09716247773)<1e-3,"NASA root Gibbs mismatch");
  }
 }
 std::cout<<"ion ideal TP: PASS\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
