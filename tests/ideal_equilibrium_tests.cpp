#include "ideal_equilibrium.hpp"
#include "mx_tv.hpp"
#include "mx_balance_projection.hpp"
#include "mx_diluted_traces.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
void projected_log_trace_tests(){
 // XH cancels from X-H. The two free atoms can be compared even
 // when neither amount can be represented as a positive double.
 const Species xh{"XH",{1,1}},x{"X",{1}},h{"H",{0,1}};
 const std::vector<int> active{0,1};
 std::vector<const Species*> rows{&xh,&x,&h};
 Request request{400,standard_pressure,{1,1},{}};
 const detail::MXBalanceProjection projection{request,active,rows};
 std::vector<Amount> amounts{{"XH",false,1},{"X",false,0,0,0,true,-800},{"H",false,0,0,0,true,-800}};
 const auto reject=[&](const char* reason){
  try{projection.verify_traces(amounts);}catch(const TPNumericalError&){return;}
  throw std::runtime_error(reason);
 };
 projection.verify_traces(amounts);
 amounts[1].log_trace_moles+=1e-5;
 reject("unbalanced logarithmic vapor traces");
 amounts[1].log_trace_moles=-800;
 amounts[2].trace=false;
 reject("one-sided logarithmic vapor trace");
 amounts[1].trace=false;
 projection.verify_traces(amounts);
 amounts[1].moles=1e-30;
 reject("ordinary vapor check bypassed without traces");
 amounts[1]={"X",false,0,0,0,true,-800};
 amounts[2]={"H",false,0,0,0,true,-800};
 request.element_moles[0]=std::nextafter(1.,2.);
 reject("trace-only projection lost the original feed excess");
 request.element_moles[0]=1;
 const Species x2{"X2",{2}};
 rows[1]=&x2;
 amounts[1].name="X2";
 reject("logarithmic projection ignored atom count");
 amounts[2].log_trace_moles+=std::log(2.);
 projection.verify_traces(amounts);
 const Species xp{"X+",{1},false,{},true,0,"",1},electron{"e-",{},false,{},true,0,"",-1};
 request.ionized=true;
 rows={&xh,&xp,&h,&electron};
 amounts={{"XH",false,1},{"X+",false,0,1,0,true,-800},{"H",false,0,0,0,true,-800},{"e-",false,0,-1,0,true,-800}};
 projection.verify_traces(amounts);
 amounts.back().log_trace_moles-=1e-5;
 reject("trace charge mismatch despite balanced atoms");
}
void projected_balance_tests(){
 projected_log_trace_tests();
 // In XZ and YW, X+Y-Z-W vanishes. A relative error in atomic vapor
 // below the ULP of the solids must still be detected. With charged
 // carriers, that direction minus the charge also cancels X+ and Z-.
 const std::vector<Species> data{
  {"XZ",{1,0,1},true},{"XW",{1,0,0,1},true},
  {"YZ",{0,1,1},true},{"YW",{0,1,0,1},true},
  {"X",{1}},{"Z",{0,0,1}},{"X+",{1},false,{},true,0,"",1},
  {"Z-",{0,0,1},false,{},true,0,"",-1}};
 const std::vector<int> active{0,1,2,3};
 for(bool ion:{false,true}){
  Request request{1100,standard_pressure,{2,2,2,2},{},ion};
  std::vector<const Species*> rows;
  for(const auto& a:data)if(ion || !a.charge)rows.push_back(&a);
  const detail::MXBalanceProjection check_rows{request,active,rows};
  std::vector<double> n{1,1,1,1,1e-30,1e-30};
  if(ion)n.insert(n.end(),{1e-18,1e-18});
  check_rows.verify(n);
  // Exact cancellation with inactive vapor and both signs absent.
  auto solids=n;
  std::fill(solids.begin()+4,solids.end(),0.);
  check_rows.verify(solids);
  n[4]*=1.00001;
  bool rejected=false;
  try{check_rows.verify(n);}catch(const TPNumericalError&){rejected=true;}
  check(rejected,"paired solution traces hidden behind a large carrier");
 }
}
void diluted_gas_test(){
 const double n=4*std::numeric_limits<double>::min();
 const std::vector<Species> data{
  {"XH",{1,1}},{"X",{1}},{"H",{0,1}},{"XHs",{1,1},true},{"X2",{2}},
  {"X+",{1},false,{},true,0,"",1},{"X2+",{2},false,{},true,0,"",1},
  {"e-",{},false,{},true,0,"",-1}};
 IdealTPRequest q{450,standard_pressure,{1,1},{"XH","X","H"},{{"XHs"}}};
 detail::FixedPhaseFeed pinned;
 pinned.original.element_moles={1.5,1};
 pinned.fixed={{&data[4],.25}};
 q.pinned_feed=&pinned;
 Result v{};
 v.temperature_K=q.temperature_K;v.pressure_Pa=q.pressure_Pa;
 v.amounts={{"XH",false,1},{"X",false,n},{"H",false,n},{"XHs",true,n}};
 const auto mark=[&](Result& state,double total){
  return detail::mark_diluted_mx_traces(state,q,data,total);
 };
 const auto reject=[&](Result state,const char* why){
  try{mark(state,5);}catch(const std::runtime_error&){return;}
  throw std::runtime_error(why);
 };
 check(!mark(v,5) && v.amounts[1].moles==n,"diluted traces require opt-in");
 q.allow_negligible_traces=true;
 check(!mark(v,4) && !v.amounts[1].trace,"normal minimum was rounded to a trace");
 // Both atoms fall below the normal range only in the diluted gas.
 // The X-H projection must still resolve their relative amounts.
 auto unequal=v;
 unequal.amounts[2].moles*=1.00001;
 reject(unequal,"dilution hid a material mismatch");
 pinned.fixed[0].second=std::nextafter(.25,.5);
 reject(v,"dilution hid the original FIX imbalance");
 pinned.fixed[0].second=.25;
 check(mark(v,5) && !mark(v,5),"MX dilution trace detection");
 for(size_t j:{1,2})check(v.amounts[j].trace && v.amounts[j].moles==0 &&
                         v.amounts[j].log_trace_moles==std::log(n),"diluted logarithmic amount");
 check(v.amounts[0].moles==1 && !v.amounts[0].trace &&
       v.amounts[3].moles==n && !v.amounts[3].trace,"dilution affected condensate or bulk vapor");

 q.element_moles={1};q.gas_species={"X","X+","X2+","e-"};
 q.condensed_groups.clear();q.pinned_feed=nullptr;
 v.ionized=true;
 v.amounts={{"X",false,.75},{"X+",false,.25,1},{"X2+",false,n,1},{"e-",false,.25,-1}};
 v.charge_residual_mol=n;
 auto charged=v;
 charged.amounts[3].moles*=1+2e-9;
 reject(charged,"dilution hid an ion imbalance");
 check(mark(v,5) && v.amounts[2].trace && v.amounts[2].log_trace_moles==std::log(n) &&
       !v.amounts[1].trace && !v.amounts[3].trace && v.charge_residual_mol==0,
       "diluted ion trace or reported residual");
}
void negligible_gas_test(){
 std::vector<Species> data{
  {"X",{1},false,{},true,0,""},{"X2",{2},false,{},true,800,""},
  {"Xs",{1},true,{},true,4,""}};
 IdealTPRequest q{400,standard_pressure,{2},{"X","X2"},{{"Xs"}}};
 bool refused=false;
 try{(void)solve_ideal_tp(q,data);}catch(const MXPartitionUnderflow&){refused=true;}
 check(refused,"neutral trace allowed by default");

 // At standard pressure x(X2)=x(X)^2 exp(-800). Report log moles, not log fraction.
 q.allow_negligible_traces=true;
 const auto r=solve_ideal_tp(q,data).result;
 const auto& dimer=r.amounts.at(1);
 check(dimer.name=="X2" && dimer.moles==0 && dimer.trace && std::isfinite(dimer.log_trace_moles) &&
       std::abs(dimer.log_trace_moles-(std::log(2.)-800))<1e-9,"neutral dimer trace amount");
 check(!r.amounts.at(0).trace && std::abs(r.amounts.at(0).moles-2)<1e-10 &&
       !r.amounts.at(2).trace && r.amounts.at(2).condensed && r.amounts.at(2).moles==0 &&
       std::abs(r.element_residuals_mol[0])<1e-10 && r.max_kkt_residual<1e-9,
       "neutral trace affected a carrier or inactive condensate");

 data.back().synthetic_g_rt=-1;
 const auto solid=solve_ideal_tp(q,data).result;
 check(std::abs(solid.amounts.at(2).moles-2)<1e-10,"neutral condensate missing");
 for(const auto& a:solid.amounts)
  check(!a.trace && (a.condensed || a.moles==0),"inactive vapor or condensate marked as trace");
}
void trace_vapor_tests(){
 // At zero potentials the vapor coexists with two moles of an equimolar
 // solution. The X vapor is too dilute to seed a gas-only solve.
 const double g=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,60,""},{"Y",{0,1},false,{},true,-std::log(.125),""},
  {"A",{0,0,1},false,{},true,-std::log(.875),""},
  {"Xs",{1},true,{},true,g,""},{"Ys",{0,1},true,{},true,g,""}};
 IdealTPRequest q{850,standard_pressure,{},{"X","Y","A"},{{"Xs","Ys"}}};
 for(double vapor:{1.,4.}){
  q.element_moles={1,1+.125*vapor,.875*vapor};
  const auto result=solve_ideal_tp(q,data);
  check(result.phase_indices==std::vector<size_t>{0,0,0,1,1} && result.result.max_kkt_residual<1e-9,
        "trace vapor phase identity or KKT");
  const std::vector<double> expected{vapor*std::exp(-60.),.125*vapor,.875*vapor,1,1};
  for(size_t i=0;i<expected.size();++i)
   check(std::abs(result.result.amounts.at(i).moles/expected[i]-1)<1e-9,"trace vapor equilibrium amount");
 }
 // A second identical solution is ambiguous. A failed retry must preserve
 // the original singularity rather than return an unverified equilibrium.
 data.push_back({"Xs2",{1},true,{},true,g,""});
 data.push_back({"Ys2",{0,1},true,{},true,g,""});
 q.condensed_groups.push_back({"Xs2","Ys2"});
 bool singular=false;
 try{(void)solve_ideal_tp(q,data);}catch(const TPSingularError&){singular=true;}
 check(singular,"ambiguous trace solution lost the original singularity");
}
void zirconium_vapor_test(){
 const auto& data=nasa_species();
 IdealTPRequest q{850,standard_pressure,{},{"Ar","Zr","Mg","Mg2"},{{"Mg(cr)","Zr(a)"}}};
 q.element_moles[*element_index("Mg")]=q.element_moles[*element_index("Zr")]=1;
 q.element_moles[*element_index("Ar")]=4;
 const auto r=solve_ideal_tp(q,data);
 check(r.phase_indices==std::vector<size_t>{0,0,0,0,1,1} && r.result.max_kkt_residual<1e-9,
       "Mg-Zr vapor phase identity or KKT");
 const auto& a=r.result.amounts;
 const double gas=a[0].moles+a[1].moles+a[2].moles+a[3].moles,solid=a[4].moles+a[5].moles;
 const double dg=nasa_properties(find_species(data,"Zr(a)"),850).g_rt-nasa_properties(find_species(data,"Zr"),850).g_rt;
 check(a[1].moles>0 && a[4].moles>0 && a[5].moles>0 &&
       std::abs(std::log(a[1].moles/gas)-std::log(a[5].moles/solid)-dg)<1e-9,"Zr vapor equilibrium");
}
void dimer_vapor_test(){
 // With Mg-like X and Zr-like Y, an atomic gas start makes Y2
 // dominate by more than 20 orders of magnitude. Set the exact
 // equilibrium at zero X and Y potentials with a 1:2 solid solution.
 const std::vector<Species> data{
  {"A",{0,0,1},false,{},true,-19,""},{"Y",{0,1},false,{},true,120,""},
  {"Y2",{0,2},false,{},true,180,""},{"X",{1},false,{},true,12,""},
  {"X2",{2},false,{},true,26,""},{"Xs",{1},true,{},true,std::log(3.),""},
  {"Ys",{0,1},true,{},true,std::log(1.5),""}};
 for(double pressure:{1.,10.}){
  const double x=4*std::exp(-12.)/pressure,x2=4*std::exp(-26.)/pressure;
  const double y=4*std::exp(-120.)/pressure,y2=4*std::exp(-180.)/pressure;
  const double carrier=4-x-x2-y-y2;
  IdealTPRequest q{500,pressure*standard_pressure,{1+x+2*x2,2+y+2*y2,carrier},
                   {"A","Y","Y2","X","X2"},{{"Xs","Ys"}}};
  const auto r=solve_ideal_tp(q,data);
  const std::vector<double> expected{carrier,y,y2,x,x2,1,2};
  check(r.result.max_kkt_residual<1e-9 && r.result.amounts.size()==expected.size(),"dimer vapor KKT");
  for(size_t i=0;i<expected.size();++i)
   check(std::abs(r.result.amounts[i].moles/expected[i]-1)<1e-9,"dimer vapor equilibrium");
 }
}
void shared_element_test(){
 // A and B bind the same element X. The usual element tolerances
 // cannot distinguish zero vapor from a signed excess of two ulps.
 std::vector<Species> data{
  {"A",{1},false,{},true,0,""},{"B",{0,1},false,{},true,0,""},
  {"X",{0,0,1},false,{},true,0,""},
  {"AX",{1,0,1},true,{},true,-2,""},{"BX",{0,1,1},true,{},true,-10,""}};
 IdealTPRequest q{850,standard_pressure,{.5,.5,1.},{"A","B","X"},{{"AX","BX"}}};
 data.push_back({"X+",{0,0,1},false,{},true,60,"",1});
 data.push_back({"e-",{},false,{},true,60,"",-1});
 for(bool ion:{false,true})for(double excess:{0.,0x1p-49,-0x1p-49}){
  q.element_moles[2]=1+excess;
  auto request=q;
  if(ion)request.gas_species.insert(request.gas_species.end(),{"X+","e-"});
  const auto r=ion ? solve_ion_ideal_tp(request,data) : solve_ideal_tp(request,data);
  const auto& a=r.result.amounts;
  const auto g=request.gas_species.size();
  check(a[g].moles>0 && a[g+1].moles>0,"shared element solution absent");
  if(excess==0)check(r.result.properties.ideal_gas_volume_m3==0,"spurious gas in stoichiometric solution");
  else check(std::abs((a[2].moles+(ion?a[3].moles:0)-a[0].moles-a[1].moles)/excess-1)<1e-8,"wrong signed gas excess");
 }
 // At a given solution composition the minimum vapor pressure is
 // 2 sqrt(x_AX exp(g_AX) + x_BX exp(g_BX)) in standard pressure units.
 // With a 3:1 feed it is 1.015, with an equimolar start it is 1.421.
 data[3].synthetic_g_rt=std::log(.01);
 data[4].synthetic_g_rt=0;
 q.element_moles={.75,.25,1.};
 q.pressure_Pa=1.2*standard_pressure;
 const auto dry=solve_ideal_tp(q,data);
 check(dry.result.properties.ideal_gas_volume_m3==0 &&
       std::abs(dry.result.amounts.at(3).moles-.75)<1e-10,"missed stable gas-free solution");
 q.pressure_Pa=.1*standard_pressure;
 const auto wet=solve_ideal_tp(q,data);
 check(wet.result.properties.ideal_gas_volume_m3>0,"unstable gas-free solution");
 // A pure solid excludes the unconstrained gas minimum. An interior
 // point still certifies the gas and the pure solid as both inactive.
 q.element_moles={.5,.5,1};
 q.pressure_Pa=standard_pressure;
 data[4].synthetic_g_rt=std::log(.01);
 data.push_back({"As",{1},true,{},true,std::log(.025),""});
 q.condensed_groups.insert(q.condensed_groups.begin(),{"As"});
 const auto bounded=solve_ideal_tp(q,data);
 check(bounded.result.properties.ideal_gas_volume_m3==0 && bounded.result.amounts.at(3).moles==0,
       "missed gas-free solution near a competing solid");
 // A deficit in X now leaves A in the pure solid. The same excess
 // must instead enter the vapor, since a negative solid is impossible.
 q.element_moles[2]=1-0x1p-49;
 const auto solid=solve_ideal_tp(q,data);
 check(solid.result.properties.ideal_gas_volume_m3==0 &&
       std::abs(solid.result.amounts.at(3).moles/0x1p-49-1)<1e-10,"lost third solid in traces");
 q.element_moles[2]=1+0x1p-49;
 const auto vapor=solve_ideal_tp(q,data);
 check(vapor.result.properties.ideal_gas_volume_m3>0 && vapor.result.amounts.at(3).moles==0,
       "incorrect sign of excess at pure-solid boundary");
}
void oxide_vapor_test(){
 const auto& data=nasa_species();
 IdealTPRequest q{850,standard_pressure,{},
    {"O2","O","O3","Ar","Ca","CaO","Ca2","Zr","ZrO","ZrO2"},
    {{"CaO(cr)","Zr(a)"},{"ZrO2(III)"}}};
 q.element_moles[*element_index("Ca")]=q.element_moles[*element_index("O")]=1;
 q.element_moles[*element_index("Zr")]=1;
 q.element_moles[*element_index("Ar")]=4;
 const auto r=solve_ideal_tp(q,data);
 const auto& a=r.result.amounts;
 check(r.result.max_kkt_residual<1e-9 && a.size()==13 && a[10].moles>0 && a[11].moles>0,
       "CaO-Zr phase equilibrium");
 const double ca=a[4].moles+2*a[6].moles;
 const double o=2*a[0].moles+a[1].moles+3*a[2].moles+a[8].moles+2*(a[9].moles+a[12].moles);
 check(ca>0 && o>0 && std::abs(ca/o-1)<1e-9,"Ca-O trace balance");
 // The third phase can be much smaller than one ULP of the feed.
 q.temperature_K=500;
 const auto cold=solve_ideal_tp(q,data);
 const auto& c=cold.result.amounts;
 check(c[12].moles>0 && c[12].moles<1e-18 && std::abs(c[4].moles/(2*c[12].moles)-1)<1e-9,
       "trace zirconia lost in a mixed phase");
 // A nearly coincident second zirconia phase cannot be reported inactive.
 auto conflict=data;
 auto other=find_species(data,"ZrO2(III)");
 other.name="other zirconia";
 other.synthetic_g_rt=nasa_properties(other,q.temperature_K).g_rt+5e-9;
 other.synthetic=true;
 conflict.push_back(other);
 q.condensed_groups.insert(q.condensed_groups.begin(),{other.name});
 bool singular=false;
 try{(void)solve_ideal_tp(q,conflict);}catch(const TPSingularError&){singular=true;}
 check(singular,"uncertain pure phase accepted in MX");
}
void pure_phase_restart_test(){
 // At P0 all four atoms have partial pressure P0/4 in equilibrium
 // with an equimolar solution. The pure comparison state is all gas.
 const double g=std::log(4.),s=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,g,""},{"Y",{0,1},false,{},true,g,""},
  {"Z",{0,0,1},false,{},true,g,""},{"A",{0,0,0,1},false,{},true,g,""},
  {"Xs",{1},true,{},true,s,""},{"Ys",{0,1},true,{},true,s,""},
  {"Zs",{0,0,1},true,{},true,2,""}};
 IdealTPRequest q{700,standard_pressure,{2,2,1,1},{"X","Y","Z","A"},{{"Xs","Ys"},{"Zs"}}};
 Result pure{};
 pure.temperature_K=q.temperature_K;
 pure.pressure_Pa=q.pressure_Pa;
 pure.amounts={{"X",false,2},{"Y",false,2},{"Z",false,1},{"A",false,1},
               {"Xs",true,0},{"Ys",true,0},{"Zs",true,0}};
 const auto r=detail::retry_ideal_tp(q,data,pure);
 check(r.result.max_kkt_residual<1e-9 && r.phase_indices==std::vector<size_t>{0,0,0,0,1,1,2},
       "pure-phase start lost KKT or solution groups");
 for(size_t i=0;i<7;++i)
  check(std::abs(r.result.amounts.at(i).moles-(i==6?0.:1.))<1e-9,"pure comparison used as final MX state");
 // Three physical balances also suffice for the pure-phase start.
 // With X+ and e- both at x moles, the gas equilibrium at P0 is
 // 4*x^2=(2-x)*(5+x). The binary phase has activity below one.
 auto three=q;
 three.element_moles[3]=0;
 three.gas_species={"X","Y","Z","X+","e-"};
 auto plasma=data;
 plasma.push_back({"X+",{1},false,{},true,g,"",1});
 plasma.push_back({"e-",{},false,{},true,g,"",-1});
 auto ions=pure;
 ions.amounts[3]={"X+",false,0};
 ions.amounts.insert(ions.amounts.begin()+4,Amount{"e-",false,0});
 const auto gas=detail::retry_ion_ideal_tp(three,plasma,ions);
 const double x=(std::sqrt(209.)-3)/10;
 const double expected[]={2-x,2,1,x,x,0,0,0};
 check(gas.result.max_kkt_residual<1e-9 && gas.result.amounts.size()==8,"ternary ionized MX start");
 for(size_t i=0;i<8;++i)
  check(std::abs(gas.result.amounts[i].moles-expected[i])<1e-9,"ternary ionized gas equilibrium");
 // Without neutral X the start is unavailable. Preserve the original
 // diagnostic instead of reporting a singularity before any iteration.
 ions.amounts[0].moles=0;
 ions.amounts[3].moles=ions.amounts[4].moles=2;
 bool unavailable=false;
 try{(void)detail::retry_ion_ideal_tp(three,plasma,ions);}
 catch(const TPNumericalError&){unavailable=true;}
 check(unavailable,"inapplicable ionized MX start reported a singularity");
 const auto rejected=[&]{
  try{(void)detail::retry_ideal_tp(q,data,pure);}catch(const TPNumericalError&){return true;}
  return false;
 };
 pure.amounts[2].moles=0;
 check(rejected(),"missing neutral vapor in pure-phase start");
 q.gas_species.clear();
 q.condensed_groups={{"Xs"},{"Ys","Zs"}};
 pure.amounts.erase(pure.amounts.begin(),pure.amounts.begin()+4);
 check(rejected(),"missing gas phase in pure-phase start");
}
void absent_binary_margin_test(){
 // At P/P0=2 each of the four neutral vapours has unit activity
 // after including its standard-state term. All potentials are zero.
 const double g=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,g,""},{"Y",{0,1},false,{},true,g,""},
  {"Z",{0,0,1},false,{},true,g,""},{"A",{0,0,0,1},false,{},true,g,""},
  {"ZA",{0,0,1,1},true,{},true,0,""},{"Xs",{1},true,{},true,1,""},
  {"Ys",{0,1},true,{},true,1,""},{"XZ",{1,0,1},true,{},true,1,""}};
 Result state{};
 state.temperature_K=700;
 state.pressure_Pa=2*standard_pressure;
 state.amounts={{"X",false,1},{"Y",false,1},{"Z",false,1},{"A",false,1},
                {"ZA",true,1},{"Xs",true,0},{"Ys",true,0},{"XZ",true,0}};
 const auto stable=[&]{return detail::stable_without_binary(state,5,data,nullptr);};
 check(stable(),"stable absent solution rejected");
 data.back().synthetic_g_rt=5e-9;
 check(!stable(),"near-saturated pure solid accepted alongside inactive MX");
 data.back().synthetic_g_rt=1;
 data[4].synthetic_g_rt=1e-6;
 check(!stable(),"unstable active pure solid accepted alongside inactive MX");
 data[4].synthetic_g_rt=0;
 data[5].synthetic_g_rt=data[6].synthetic_g_rt=g+5e-9;
 check(!stable(),"ambiguous combined activity accepted");
 data[5].synthetic_g_rt=data[6].synthetic_g_rt=.5;
 check(!stable(),"two unsaturated pure phases concealed a stable binary solution");
 data[5].synthetic_g_rt=data[6].synthetic_g_rt=1;
 state.amounts[3].moles=0;
 check(!stable(),"missing atomic vapour accepted");
 state.amounts[3].moles=1;
 state.amounts[5].moles=1;
 state.amounts[6].moles=3;
 data[5].synthetic_g_rt=std::log(4.);
 data[6].synthetic_g_rt=std::log(4./3);
 const auto active=[&]{return detail::binary_phase_residual(state,5,data,nullptr);};
 check(!stable() && active() && *active()<1e-12,"binary activity verification");
 std::swap(state.amounts[5].moles,state.amounts[6].moles);
 check(!active(),"incorrect binary fractions accepted");
 state.amounts[5].moles=0;
 check(!active(),"one positive member accepted");
 state.amounts[5].moles=1;
 state.amounts[6].moles=3;
 data.back().synthetic_g_rt=5e-9;
 check(!active(),"indeterminate competitor accepted at a verified binary ratio");
}
void inactive_solution_test(){
 // X, Y, Z model Zr, Si, S. The three pure solids pin all three
 // potentials at zero. Z2 in the vapor leaves a trace of solid XY.
 std::vector<Species> data{
  {"X",{1},false,{},true,60,""},{"Y",{0,1},false,{},true,60,""},
  {"Z",{0,0,1},false,{},true,60,""},{"Z2",{0,0,2},false,{},true,50,""},
  {"A",{0,0,0,1},false,{},true,0,""},
  {"Xs",{1},true,{},true,2,""},{"YZs",{0,1,1},true,{},true,2,""},
  {"XZ2s",{1,0,2},true,{},true,0,""},{"XY2s",{1,2},true,{},true,0,""},
  {"XYs",{1,1},true,{},true,0,""}};
 IdealTPRequest q{850,standard_pressure,{1,1,1,4},{"X","Y","Z","Z2","A"},
                  {{"Xs","YZs"},{"XZ2s"},{"XY2s"},{"XYs"}}};
 const auto r=solve_ideal_tp(q,data);
 const auto& a=r.result.amounts;
 check(r.result.max_kkt_residual<1e-9 && a.size()==10 && a[5].moles==0 && a[6].moles==0,
       "inactive solution or KKT");
 check(std::abs(a[7].moles-.5)<1e-10 && std::abs(a[8].moles-.5)<1e-10 &&
       std::abs(a[9].moles/(8*std::exp(-50.))-1)<1e-9,"pure phases with inactive solution");
 // Each component alone is clearly inactive, but the original solution
 // has log(z) = -5e-9, within the stability uncertainty interval.
 data[5].synthetic_g_rt=data[6].synthetic_g_rt=std::log(2.)+5e-9;
 bool singular=false;
 try{(void)solve_ideal_tp(q,data);}catch(const TPSingularError&){singular=true;}
 check(singular,"uncertain inactive solution accepted");
}
void compound_solution_test(){
 // Cu2O has the sum of the two MX formulas. At the minimum of
 // their partition the gas is unstable against condensation only
 // after the potentials move along the free elemental direction.
 const double g=std::log(4.);
 std::vector<Species> data{
  {"Cu",{1},false,{},true,-.5,""},
  {"A",{1},true,{},true,g,""},{"B",{1,1},true,{},true,g,""},
  {"C",{2,1},true,{},true,0,""}};
 IdealTPRequest q{1000,standard_pressure,{2,1},{"Cu"},{{"A","B"},{"C"}}};
 const auto result=solve_ideal_tp(q,data);
 check(result.result.amounts[3].moles==1 && result.result.properties.ideal_gas_volume_m3==0 &&
       result.result.max_kkt_residual<1e-10,"pure compound lost to inactive solution");
 // At lambda=0 the activities are 3/4 and 1/4. The gas contributes
 // one eighth of a mole and the solution two moles alongside 1 mol C.
 data[0].synthetic_g_rt=std::log(8.);
 data[1].synthetic_g_rt=-std::log(.75);
 IdealTVRequest tv{1000,gas_constant*1000/standard_pressure,{4.125,1.5},{"Cu"},{{"A","B"},{"C"}}};
 const auto state=solve_ideal_tv(tv,data).result;
 const double expected[]={.125,1.5,.5,1};
 for(size_t i=0;i<4;++i)
  check(std::abs(state.amounts.at(i).moles-expected[i])<1e-10,"compound alongside a binary solution");
 check(std::abs(state.pressure_Pa/standard_pressure-.125)<1e-12 && state.max_kkt_residual<1e-10,
       "gas pressure over coexisting phases");
}
void binary_compound_volume_test(){
 // At lambda_X=lambda_Y=0 both solution activities are 1/2.
 // The free vapor is below the pressure grid and both extra phases
 // must still satisfy their independent stability tests.
 const double g=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,110,""},{"Y",{0,1},false,{},true,120,""},
  {"A",{3,4},true,{},true,g,""},{"B",{2,3},true,{},true,g,""},
  {"Xs",{1},true,{},true,3,""},{"XYs",{1,1},true,{},true,4,""}};
 IdealTVRequest q{850,.1,{5,7},{"X","Y"},{{"Xs"},{"A","B"},{"XYs"}}};
 const auto result=solve_ideal_tv(q,data);
 const auto& state=result.result;
 const double expected=standard_pressure*(std::exp(-110.)+std::exp(-120.));
 check(std::abs(state.pressure_Pa/expected-1)<1e-10 && state.max_kkt_residual<1e-9 &&
       std::abs(state.properties.ideal_gas_volume_m3-.1)<1e-11 &&
       result.phase_indices==std::vector<size_t>{0,0,1,2,2,3},"binary compound vapor pressure");
 const auto& n=state.amounts;
 check(n[2].moles==0 && n[5].moles==0 && std::abs(n[3].moles-1)<1e-10 &&
       std::abs(n[4].moles-1)<1e-10,"binary compound phase stability");
 // At the same potentials Xs is now too close to saturation.
 data[4].synthetic_g_rt=5e-9;
 bool rejected=false;
 try{(void)solve_ideal_tv(q,data);}catch(const std::runtime_error&){rejected=true;}
 check(rejected,"uncertain competing solid ignored in a binary volume solve");
}
void projected_solution_test(){
 // XY dominates the zero and monatomic starts. At equilibrium the Xs
 // phase fixes lambda_X=-35, and lambda_Y=-35 gives one mole of XY.
 // The equimolar solution has unit activity coefficients and x_i=1/2.
 const double g=std::log(2.);
 std::vector<Species> data{
  {"X",{1},false,{},true,10,""},{"Y",{0,1},false,{},true,10,""},
  {"Z",{0,0,1},false,{},true,std::log(8.),""},{"W",{0,0,0,1},false,{},true,std::log(8.),""},
  {"A",{0,0,0,0,1},false,{},true,g,""},{"XY",{1,1},false,{},true,std::log(4.)-70,""},
  {"Xs",{1},true,{},true,-35,""},{"Zs",{0,0,1},true,{},true,g,""},{"Ws",{0,0,0,1},true,{},true,g,""}};
 IdealTPRequest q{850,standard_pressure,{2,1,1.5,1.5,2},{"X","Y","Z","W","A","XY"},{{"Xs"},{"Zs","Ws"}}};
 const auto result=solve_ideal_tp(q,data);
 check(result.phase_indices==std::vector<size_t>{0,0,0,0,0,0,1,2,2} && result.result.max_kkt_residual<1e-9,
       "projected solution phase identity or KKT");
 const std::vector<double> expected{4*std::exp(-45.),4*std::exp(-45.),.5,.5,2,1,1,1,1};
 for(size_t i=0;i<expected.size();++i)
  check(std::abs(result.result.amounts.at(i).moles/expected[i]-1)<1e-9,"projected solution equilibrium amount");
 // The trial basis does not establish stability against a nearly equal solid.
 data.push_back({"Xs2",{1},true,{},true,-35+5e-9,""});
 q.condensed_groups.push_back({"Xs2"});
 bool singular=false;
 try{(void)solve_ideal_tp(q,data);}catch(const TPSingularError&){singular=true;}
 check(singular,"uncertain phase accepted after projected start");
}
void gas_phase_size_tests(){
 std::vector<Species> catalog;IdealTPRequest req;req.temperature_K=1000;req.pressure_Pa=100000;req.element_moles={1,0,0,0};
 for(int i=0;i<513;++i){const auto name="many_gas_"+std::to_string(i);catalog.push_back({name,{1,0,0,0},false,{},true,0,""});req.gas_species.push_back(name);}
 for(size_t count:{100u,101u,141u,512u}) {auto q=req;q.gas_species.resize(count);const auto r=solve_ideal_tp(q,catalog).result;
  check(r.amounts.size()==count && r.max_kkt_residual<1e-8 && std::abs(r.element_residuals_mol[0])<1e-9,"many gas balance/KKT");
  for(const auto& a:r.amounts)check(a.moles>0 && std::abs(a.moles-1.0/count)<1e-9,"many gas species amount");}
 bool rejected=false;try{(void)solve_ideal_tp(req,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"513 gas species accepted");
 auto condensed=req;condensed.gas_species.resize(1);condensed.condensed_groups={std::vector<std::string>(101,"ignored")};rejected=false;
 try{(void)solve_ideal_tp(condensed,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"101 condensed species accepted");
 auto phases=condensed;phases.condensed_groups=std::vector<std::vector<std::string>>(200,{"ignored"});rejected=false;
 try{(void)solve_ideal_tp(phases,catalog);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"201 total phases accepted");
 auto large=req;large.gas_species.resize(512);size_t calls=0;const auto start=CalculationBudget::Clock::now();
 CalculationBudget deadline(start+std::chrono::seconds(1),[&]{return ++calls>100?start+std::chrono::seconds(2):start;});large.budget=&deadline;rejected=false;
 try{(void)solve_ideal_tp(large,catalog);}catch(const CalculationCancelled& e){rejected=e.reason()==CalculationCancelled::Reason::deadline;}check(rejected && calls>100,"large gas deadline ignored");
}
void phase_pivot_test(){
 // The stable replacement has a nonzero composition, but the Gram
 // matrix of its scaled gradient is below the pivot threshold.
 const std::vector<Species> data{
  {"X",{1},false,{},true,0,""},{"Xs",{1e-8},true,{},true,-1,""},
  {"X+",{1},false,{},true,1,"",1},{"e-",{},false,{},true,1,"",-1}};
 IdealTPRequest q{1000,standard_pressure,{1},{"X"},{{"Xs"}}};
 for(bool ionized:{false,true}){
  if(ionized)q.gas_species={"X","X+","e-"};
  try{
   if(ionized)(void)solve_ion_ideal_tp(q,data);
   else (void)solve_ideal_tp(q,data);
   throw std::runtime_error("unverified phase pivot accepted");
  }catch(const MXActiveSetStall& e){
   check(std::string(e.what())=="no independent phase pivot","phase pivot diagnostic lost");
  }
 }
}
int main(){try{
 phase_pivot_test();
 gas_phase_size_tests();
 projected_balance_tests();
 diluted_gas_test();
 negligible_gas_test();
 trace_vapor_tests();
 zirconium_vapor_test();
 dimer_vapor_test();
 oxide_vapor_test();
 shared_element_test();
 pure_phase_restart_test();
 absent_binary_margin_test();
 inactive_solution_test();
 projected_solution_test();
 binary_compound_volume_test();
 compound_solution_test();
 std::vector<Species> d{{"Cgas",{1,0,0,0},false,{},true,5,""},{"Ngas",{0,0,0,1},false,{},true,0,""},{"Csolid",{1,0,0,0},true,{},true,0,""},{"Nsolid",{0,0,0,1},true,{},true,2,""}};
 IdealTPRequest q;q.temperature_K=1000;q.pressure_Pa=100000;q.element_moles={1,0,0,1};q.gas_species={"Cgas","Ngas"};q.condensed_groups={{"Csolid","Nsolid"}};
 auto r=solve_ideal_tp(q,d);check(r.result.amounts.size()==4 && r.phase_indices==std::vector<size_t>({0,0,1,1}),"phase identities");
 for(auto x:r.result.element_residuals_mol)check(std::abs(x)<1e-8,"balance");
 check(r.result.amounts[2].moles>0 && r.result.amounts[3].moles>0,"solution missing");
 check(r.result.max_kkt_residual<1e-8,"KKT");
 auto gas_only=q;gas_only.condensed_groups.clear();const auto pure_gas=solve_ideal_tp(gas_only,d);
 check(std::abs(pure_gas.result.properties.entropy_J_per_K-(-5+2*std::log(2.0))*gas_constant)<1e-8,"gas mixing entropy");
 // Avoid premature underflow in n/P when the final volume is representable.
 IdealTPRequest extreme;extreme.temperature_K=1e200;extreme.pressure_Pa=1e308;extreme.element_moles={1e-100,0,0,0};extreme.gas_species={"Cgas"};
 const auto scaled=solve_ideal_tp(extreme,d);
 check(std::abs(scaled.result.properties.ideal_gas_volume_m3/(gas_constant*1e-208)-1)<1e-12,"gas volume intermediate underflow");
 extreme.temperature_K=1e-300;bool volume_rejected=false;try{(void)solve_ideal_tp(extreme,d);}catch(const TPNumericalError&){volume_rejected=true;}
 check(volume_rejected,"unrepresentable positive gas volume accepted");
 auto liquid_only=q;liquid_only.gas_species.clear();const auto pure_liquid=solve_ideal_tp(liquid_only,d);
 check(std::abs(pure_liquid.result.properties.entropy_J_per_K-(-2+2*std::log(2.0))*gas_constant)<1e-8,"solution mixing entropy");
 // Two independent solutions compete with an additional pure phase.
 auto multiple=d;multiple.push_back({"CsolidB",{1,0,0,0},true,{},true,1,""});
 multiple.push_back({"NsolidB",{0,0,0,1},true,{},true,-.2,""});
 multiple.push_back({"Cpure",{1,0,0,0},true,{},true,-.4,""});
 auto two=q;two.condensed_groups={{"Csolid","Nsolid"},{"CsolidB","NsolidB"},{"Cpure"}};
 const auto mix=solve_ideal_tp(two,multiple);
 check(mix.phase_indices==std::vector<size_t>({0,0,1,1,2,2,3}),"multiple solution identities");
 check(std::abs(mix.result.amounts[4].moles-.32731082)<1e-7 && std::abs(mix.result.amounts[5].moles-1)<1e-8 && std::abs(mix.result.amounts[6].moles-.67268918)<1e-7,"two-solution comparison");
 auto p=nasa_properties(d[2],1000);(void)p;
 auto duplicate=q;duplicate.condensed_groups.push_back({"Csolid"});bool rejected=false;try{(void)solve_ideal_tp(duplicate,d);}catch(const std::invalid_argument&){rejected=true;}check(rejected,"duplicate identity");
 // One hundred competing phases must not require enumeration of all subsets.
 std::vector<Species> many;IdealTPRequest large;large.temperature_K=1000;large.pressure_Pa=100000;large.element_moles={1,0,0,0};
 for(int i=0;i<100;++i){auto name="P"+std::to_string(i);many.push_back({name,{1,0,0,0},true,{},true,100.0-i,""});large.condensed_groups.push_back({name});}
 auto best=solve_ideal_tp(large,many);check(best.result.amounts.size()==100 && best.result.amounts.back().moles>0.999999,"100 phase search");
 check(best.result.properties.ideal_gas_volume_m3==0,"fully condensed volume");
 // Equal phases do not have a unique amount distribution.
 many[98].synthetic_g_rt=many[99].synthetic_g_rt;
 rejected=false;try{(void)solve_ideal_tp(large,many);}catch(const std::runtime_error&){rejected=true;}check(rejected,"degenerate phase accepted");
 CalculationBudget stop;stop.cancel();q.budget=&stop;rejected=false;try{(void)solve_ideal_tp(q,d);}catch(const CalculationCancelled&){rejected=true;}check(rejected,"cancel");
 size_t calls=0;const auto start=CalculationBudget::Clock::now();CalculationBudget deadline(start+std::chrono::seconds(1),[&]{return ++calls>20?start+std::chrono::seconds(2):start;});q.budget=&deadline;
 rejected=false;try{(void)solve_ideal_tp(q,d);}catch(const CalculationCancelled& e){rejected=e.reason()==CalculationCancelled::Reason::deadline;}check(rejected && calls>20,"deadline checkpoint");
 std::cout<<"ideal equilibrium tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
