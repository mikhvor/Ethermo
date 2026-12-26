#include "thermo.hpp"
#include "fixed_charge_check.hpp"
#include "condensed_tv.hpp"
#include "phase_balances.hpp"
#include "command.hpp"
#include "dos_report.hpp"
#include "dos_parser.hpp"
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
// Deterministic clock exercises cancellation at entry and inside TP/TV;
// it does not claim to interrupt arbitrary callbacks or Windows I/O.
static void budget_tests(const std::vector<Species>& all) {
  std::vector<Species> data;
  for(const char* name:{"H2","O2","H2O","H","O","OH"}) data.push_back(find_species(all,name));
  Request tp{3000,100000,{0,4,2,0},{"H2","O2","H2O","H","O","OH"}};
  const auto baseline=solve(tp,data);
  Request tv=tp;tv.pressure_Pa=0;tv.volume_m3=baseline.properties.ideal_gas_volume_m3;
  const auto baseline_tv=solve(tv,data);
  const auto check_cancel=[&](Request request, CalculationCancelled::Reason reason, CalculationBudget& budget) {
    request.budget=&budget;bool caught=false;
    try { (void)solve(request,data); }
    catch(const CalculationCancelled& e) { caught=e.reason()==reason; }
    catch(const std::runtime_error&) { throw std::runtime_error("cooperative stop became numerical failure"); }
    check(caught,"cooperative stop was swallowed");
  };
  auto shared=std::make_shared<CancellationState>();
  CalculationBudget shared_budget((CalculationBudget::TimePoint::max)(), {}, shared);
  auto second_owner=shared;shared.reset();
  second_owner->cancel();
  check_cancel(tp,CalculationCancelled::Reason::cancelled,shared_budget);
  CalculationBudget cancelled;cancelled.cancel();
  check_cancel(tp,CalculationCancelled::Reason::cancelled,cancelled);
  using Clock=CalculationBudget::Clock;const auto start=Clock::time_point{},deadline=start+std::chrono::seconds(1);
  CalculationBudget expired(deadline,[&]{return deadline;});
  check_cancel(tp,CalculationCancelled::Reason::deadline,expired);
  for(const auto& entry:std::vector<std::pair<Request,Result>>{{tp,baseline},{tv,baseline_tv}}) {
    size_t calls=0;
    CalculationBudget counted(deadline,[&]{++calls;return start;});
    auto with_budget=entry.first;with_budget.budget=&counted;
    check(json(solve(with_budget,data))==json(entry.second),"budget changed successful equilibrium");
    check(calls>20,"budget checkpoints missing from inner work");
    size_t before_iterations=0;
    CalculationBudget preflight(deadline,[&]{++before_iterations;return start;});
    auto limited=entry.first;limited.budget=&preflight;bool limit_seen=false;
    try {(void)solve_with_iteration_limit(limited,data,0);}catch(const TPNumericalError&){limit_seen=true;}
    check(limit_seen && before_iterations+5<calls,"iteration checkpoints not reached");
    for(size_t threshold:{size_t(2),before_iterations+5,calls/3,2*calls/3,calls-1}) {
      size_t visited=0;
      CalculationBudget timed(deadline,[&]{return ++visited>=threshold?deadline:start;});
      check_cancel(entry.first,CalculationCancelled::Reason::deadline,timed);
      check(visited>=threshold,"deadline was not checked inside calculation");
    }
    size_t visited=0;CalculationBudget* self=nullptr;
    CalculationBudget interrupted(deadline,[&]{if(++visited==20)self->cancel();return start;});self=&interrupted;
    check_cancel(entry.first,CalculationCancelled::Reason::cancelled,interrupted);
  }
}
static void condensed_trace_tests() {
  // At standard pressure the saturated vapor fractions are exp(-g/RT).
  // A gas-only least-squares seed nearly eliminates the inert carrier.
  Request req{1000,standard_pressure,{1,3},{"Ar","C","C2","C3","C4","C5","C(c)"}};
  std::vector<Species> data{{"Ar",{0,1},false,{},true,0,"synthetic"},
                            {"C(c)",{1,0},true,{},true,0,"synthetic"}};
  for (int i=1;i<=5;++i)
    data.push_back({req.candidates[i],{double(i),0},false,{},true,i==5?72.:60.,"synthetic"});
  const auto result=solve(req,data);
  near(amount(result,"Ar"),3,1e-10,"inert carrier balance");
  near(amount(result,"C(c)"),1,1e-10,"condensed phase balance");
  for (int i=1;i<=5;++i)
    near(amount(result,req.candidates[i].c_str())/(3*std::exp(i==5?-72.:-60.)),1,1e-10,"trace carbon vapor");
}
static void forced_zero_tests() {
  // The feed contains equal amounts of A and B. Among AB and A2 only
  // A2 has a nonzero A-B coefficient, so its amount must be zero.
  const std::vector<Species> data{
    {"AB",{1,1},false,{},true,0,"synthetic"}, {"A2",{2},false,{},true,0,"synthetic"},
    {"B2",{0,2},false,{},true,0,"synthetic"}, {"B(c)",{0,1},true,{},true,-2,"synthetic"},
    {"CD",{0,0,1,1},false,{},true,0,"synthetic"}, {"D2",{0,0,0,2},false,{},true,0,"synthetic"},
    {"CD(c)",{0,0,1,1},true,{},true,2,"synthetic"}};
  // Pure-phase retries rebuild the species groups before evaluating
  // their fitted properties. Apply the same proof at that stage.
  {
    std::vector<const Species*> gases{&data[0],&data[1],&data[4],&data[5]},solids{&data[6]};
    const auto omitted=detail::reduce_neutral_candidates({1,1,1,1},gases,solids,nullptr);
    check(gases.size()==2 && gases[0]->name=="AB" && gases[1]->name=="CD" &&
          solids.size()==1 && solids[0]->name=="CD(c)" && omitted.size()==2,
          "pure-phase retry lost the reduced candidate set");
  }
  for(bool tv:{false,true}) {
    Request req{1000,standard_pressure,{1,1},{"AB","A2"}};
    if(tv) {req.pressure_Pa=0;req.volume_m3=gas_constant*1000/standard_pressure;}
    req.allow_forced_zeros=true;
    const auto single=solve(req,data);
    near(amount(single,"AB"),1,1e-10,"stoichiometric gas lost");
    check(amount(single,"A2")==0 && single.max_kkt_residual<=1e-8,"forced gas must be zero");
    // One ulp more B than A cannot be represented by AB and A2.
    // The projected sign, not a tolerance on the full feed, decides.
    auto excess=req;
    excess.element_moles[1]=std::nextafter(1.,2.);
    bool refused=false;
    try {(void)solve(excess,data);} catch(const std::runtime_error& e) {
        refused=std::string(e.what()).find("2.220446e-16")!=std::string::npos;
    }
    check(refused,"infeasible binary balance was treated as a forced zero");
    // A competing B phase invalidates the proof, even if all gases
    // are on the same side of the balance.
    for(const auto* phase:{"B2","B(c)"}) {
      auto both=req;
      both.candidates.push_back(phase);
      const auto r=solve(both,data);
      check(amount(r,"A2")>0 && amount(r,phase)>0,"opposing carrier dropped");
    }
    req.element_moles[2]=req.element_moles[3]=1;
    req.candidates.insert(req.candidates.end(),{"CD","CD(c)","D2"});
    for(int reverse=0;reverse<2;++reverse) {
      const auto r=solve(req,data);
      check(amount(r,"A2")==0 && amount(r,"D2")==0 && r.amounts.size()==5,
            "independent forced zeros depend on candidate order");
      near(amount(r,"AB"),1,1e-10,"first reduced gas");
      near(amount(r,"CD"),1,1e-10,"second reduced gas");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
  }
}
static void paired_condensed_trace_tests() {
  const auto c=*element_index("C"),si=*element_index("Si"),ar=*element_index("Ar");
  ElementVector carbon{},silicon{},argon{},carbide{};
  carbon[c]=silicon[si]=argon[ar]=carbide[c]=carbide[si]=1;
  const std::vector<Species> data{
    {"C",carbon,false,{},true,30,"synthetic"}, {"Si",silicon,false,{},true,20,"synthetic"},
    {"Ar",argon,false,{},true,0,"synthetic"}, {"SiC",carbide,false,{},true,30,"synthetic"},
    {"Si+",silicon,false,{},true,38,"synthetic",1}, {"e-",{},false,{},true,38,"synthetic",-1},
    {"C(c)",carbon,true,{},true,0,"synthetic"}, {"SiC(c)",carbide,true,{},true,0,"synthetic"}};
  for(bool ion:{false,true}) {
    Request req{1500,standard_pressure,carbide,{"C","Si","Ar","SiC","C(c)","SiC(c)"},ion};
    req.element_moles[ar]=.01;
    if(ion)req.candidates.insert(req.candidates.end(),{"Si+","e-"});
    // Both solids pin the C and Si potentials to zero. At P=P0 the
    // saturated mole fractions follow directly, including the ion pair.
    const double x=std::exp(-30.),y=std::exp(-20.),z=ion?std::exp(-38.):0.;
    const double gas=.01/(1-2*x-y-2*z),trace=gas*(y+z-x);
    for(int order=0;order<2;++order) {
      const auto r=solve(req,data);
      near(amount(r,"C(c)")/trace,1,1e-8,"paired carbon condensate trace");
      near(amount(r,"SiC(c)"),1-gas*(y+z+x),1e-10,"bulk carbide balance");
      near(amount(r,"Ar"),.01,1e-12,"paired inert carrier");
      check(r.ionized==ion && r.max_kkt_residual<=1e-8,"paired trace equilibrium");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
  }
}
static void required_condensate_tests() {
  // FIX changes C-O from -0.1 to +0.1. Only solid carbon can carry the
  // excess. At mu_C=0, x_O = x_CO and x_NO = 1.6 x_N x_O.
  std::vector<Species> data{
    {"O",{0,0,1},false,{},true,0,"synthetic"}, {"CO",{1,0,1},false,{},true,0,"synthetic"},
    {"C(c)",{1},true,{},true,0,"synthetic"}, {"CO(c)",{1,0,1},true,{},true,2,"synthetic"},
    {"N",{0,0,0,1},false,{},true,0,"synthetic"}, {"NO",{0,0,1,1},false,{},true,-std::log(1.6),"synthetic"},
    {"O2",{0,0,2},false,{},true,0,"synthetic"}};
  Request req{1500,standard_pressure,{1.1,0,1.2,.7},{"O","N","NO","CO","CO(c)","C(c)"}};
  req.fixed_species={{"O2",.1}};
  for(int order=0;order<2;++order) {
    const auto r=solve(req,data);
    near(amount(r,"O"),.4,1e-10,"free oxygen balance");
    near(amount(r,"CO"),.4,1e-10,"free CO balance");
    near(amount(r,"N"),.5,1e-10,"free nitrogen balance");
    near(amount(r,"NO"),.2,1e-10,"free NO balance");
    near(amount(r,"C(c)"),.7,1e-10,"required condensate balance");
    near(amount(r,"O2"),.1,1e-12,"fixed gas changed");
    check(amount(r,"CO(c)")==0 && r.max_kkt_residual<=1e-8,"unstable competing condensate");
    std::reverse(req.candidates.begin(),req.candidates.end());
  }
  // Now CO(c) must also be active. It pins x_CO at 0.2.
  data[3].synthetic_g_rt=std::log(.2);
  const auto both=solve(req,data);
  const double gas=.8/.6,co_solid=1-.4*gas-.32*.7/1.32;
  near(amount(both,"CO(c)"),co_solid,1e-10,"competing condensate skipped");
  near(amount(both,"C(c)"),1.1-.2*gas-co_solid,1e-10,"two active condensates");
  check(both.max_kkt_residual<=1e-8,"two-phase equilibrium");
}

static void fixed_condensate_vapor_tests() {
  const auto ar=*element_index("Ar"),cu=*element_index("Cu"),ag=*element_index("Ag");
  ElementVector argon{},copper{},dimer{},silver{};
  argon[ar]=copper[cu]=silver[ag]=1;
  dimer[cu]=2;
  const std::vector<Species> data{
    {"Ar",argon,false,{},true,0,"synthetic"}, {"Ar+",argon,false,{},true,300,"synthetic",1},
    {"Cu",copper,false,{},true,0,"synthetic"}, {"Cu2",dimer,false,{},true,5,"synthetic"},
    {"Cu+",copper,false,{},true,280,"synthetic",1}, {"Cu(c)",copper,true,{},true,-20,"synthetic"},
    {"Ag",silver,false,{},true,0,"synthetic"}, {"e-",{},false,{},true,0,"synthetic",-1},
    {"Ag(c)",silver,true,{},true,-50,"synthetic"}};
  Request req{1000,standard_pressure,{},{"Ar","Ar+","Cu","Cu2","Cu+","Cu(c)","Ag","e-"},true};
  req.element_moles[ar]=13.47;req.element_moles[cu]=2.69;req.element_moles[ag]=2.44;
  const auto baseline=solve(req,data);
  req.element_moles[ag]+=.25;
  req.fixed_species={{"Ag(c)",.25}};
  const auto r=solve(req,data);
  near(amount(r,"Ag(c)"),.25,0,"fixed Ag condensate");
  for(const auto& item:baseline.amounts)
    near(amount(r,item.name.c_str())/item.moles,1,1e-8,"fixed solid changed independent vapor equilibrium");
  double gas=0;
  for(const auto& item:r.amounts)if(!item.condensed)gas+=item.moles;
  near(r.properties.ideal_gas_volume_m3*standard_pressure/(gas*gas_constant*req.temperature_K),1,1e-9,"fixed solid gas volume");
  // Cu(c) pins x_Cu=exp(-20), so x_Cu+ * x_e = exp(-300) at P=P0.
  near(amount(r,"Cu")/(gas*std::exp(-20.)),1,1e-8,"fixed solid saturated Cu");
  near(amount(r,"Cu2")/(gas*std::exp(-45.)),1,1e-8,"fixed solid saturated Cu2");
  const double ne=amount(r,"e-");
  near(amount(r,"Cu+")*ne/(gas*gas*std::exp(-300.)),1,1e-8,"fixed solid Cu ion equilibrium");
  near(amount(r,"Ar+")*ne/(gas*amount(r,"Ar")*std::exp(-300.)),1,1e-8,"fixed solid Ar ion equilibrium");
  near((amount(r,"Ar+")+amount(r,"Cu+"))/ne,1,1e-8,"fixed solid vapor charge");
}
static void fixed_compound_vapor_tests() {
  // After fixing 0.5 mol of XY(c), n_X=n_Y=t and n_XY=1-t.
  // At RT/V=P0, t^2/(1-t)=exp(-120). The positive root rounds to
  // exp(-60), far below one ulp of the molecular gas amount.
  const std::vector<Species> data{
    {"X",{1},false,{},true,20,"synthetic"}, {"Y",{0,1},false,{},true,-20,"synthetic"},
    {"XY",{1,1},false,{},true,-120,"synthetic"}, {"XY(c)",{1,1},true,{},true,-130,"synthetic"},
    {"Z",{0,0,1},false,{},true,0,"synthetic"}};
  const double trace=std::exp(-60.),v=gas_constant*1000/standard_pressure;
  for(bool volume:{false,true})for(double inert:{0.,2.}) {
    const double p=(1+inert+trace)*standard_pressure;
    Request req{1000,volume?0.:p,{1.5,1.5,inert},{"X","Y","XY"}};
    if(inert)req.candidates.push_back("Z");
    if(volume) {req.volume_m3=v;req.allow_fixed_condensate_volume=true;}
    req.fixed_species={{"XY(c)",.5}};
    const auto r=solve(req,data);
    near(amount(r,"XY(c)"),.5,0,"fixed compound condensate");
    near(amount(r,"XY"),1,1e-10,"free molecular gas");
    if(inert)near(amount(r,"Z"),inert,1e-10,"inert gas with fixed compound");
    for(const auto* name:{"X","Y"})near(amount(r,name)/trace,1,1e-8,"atomic trace after compound FIX");
    for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"fixed compound atom balance");
    near(r.pressure_Pa/p,1,1e-9,"fixed compound pressure");
    near(r.properties.ideal_gas_volume_m3/v,1,1e-9,"fixed compound gas volume");
    check(r.max_kkt_residual<=1e-8,"fixed compound equilibrium");
  }
}
static void fixed_atomic_ion_tests() {
  // At saturation with zero standard potentials p(X+)=p(e-)=P0.
  // At P0 the solid is absent. At 10 P0 the fixed mole of gas
  // occupies 8/10 of the gas and leaves 1/8 mol of each charge.
  for(bool same_atom:{false,true})for(bool saturated:{false,true})for(bool volume:{false,true}) {
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"}, {"Y",{0,1},false,{},true,0,"synthetic"},
      {"X+",{1},false,{},true,0,"synthetic",1}, {"e-",{},false,{},true,0,"synthetic",-1},
      {"X(s)",{1},true,{},true,0,"synthetic"}};
    const double ion=saturated?.125:1.;
    const double pressure=(saturated?10.:1.)*standard_pressure;
    Request req{1000,volume?0.:pressure,{1},{"X(s)","X+","e-"},true};
    req.element_moles[same_atom?0:1]+=1;
    req.fixed_species={{same_atom?"X":"Y",1}};
    const double v=(1+2*ion)*gas_constant*1000/pressure;
    if(volume)req.volume_m3=v;
    const auto r=solve(req,data);
    near(amount(r,same_atom?"X":"Y"),1,0,"prescribed vapor");
    near(amount(r,"X+"),ion,1e-9,"sole atomic carrier");
    near(amount(r,"e-"),ion,1e-9,"sole carrier electron");
    near(amount(r,"X(s)"),1-ion,1e-9,"sole carrier phase stability");
    near(r.pressure_Pa/pressure,1,1e-9,"sole carrier pressure");
    near(r.properties.ideal_gas_volume_m3/v,1,1e-9,"sole carrier volume");
    check(r.ionized && r.max_kkt_residual<=1e-8,"sole carrier equilibrium");
  }
  // FIX or DEL removes the only pure neutral vapor of X. The free atom
  // inventories can still form XY and Y. At RT/V=P0 their amounts are
  // one mole each up to exponentially small charge corrections. An
  // inert Z changes the total pressure but not these partial pressures.
  for(bool volume:{false,true})for(bool ionized:{false,true})
      for(double inert:{0.,.25,4.})for(double fixed:{1.,0.}) {
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"}, {"Y",{0,1},false,{},true,0,"synthetic"},
      {"XY",{1,1},false,{},true,-100,"synthetic"}, {"Z",{0,0,1},false,{},true,0,"synthetic"},
      {"X+",{1},false,{},true,30,"synthetic",1}, {"Y-",{0,1},false,{},true,30,"synthetic",-1},
      {"e-",{},false,{},true,30,"synthetic",-1},
      {"X(s)",{1},true,{},true,-40,"synthetic"}, {"XY(s)",{1,1},true,{},true,50,"synthetic"}};
    // For DEL the prescribed mole is absent from both feed and gas.
    const double pressure=(2+fixed+inert)*standard_pressure,v=gas_constant*1000/standard_pressure;
    Request req{1000,volume?0.:pressure,{1+fixed,2,inert},{"X(s)","Y","XY","XY(s)"},ionized};
    if(ionized)req.candidates.insert(req.candidates.end(),{"X+","Y-","e-"});
    if(inert)req.candidates.push_back("Z");
    if(volume)req.volume_m3=v;
    if(fixed)req.fixed_species={{"X",fixed}};
    const auto r=solve(req,data);
    if(fixed)near(amount(r,"X"),fixed,0,"fixed X with mixed carrier");
    else check(std::none_of(r.amounts.begin(),r.amounts.end(),[](const auto& a){return a.name=="X";}),
               "excluded neutral vapor returned");
    near(amount(r,"Y"),1,1e-8,"free Y after XY formation");
    near(amount(r,"XY"),1,1e-8,"missing mixed vapor");
    if(inert)near(amount(r,"Z"),inert,1e-9,"inert amount with mixed carrier");
    near(amount(r,"X(s)")+amount(r,"XY(s)"),0,0,"unstable condensed phases");
    for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"mixed carrier atom balance");
    if(ionized) {
      const double ion=std::sqrt(2.)*std::exp(-80.);
      near(amount(r,"X+")/ion,1,1e-8,"mixed carrier cation");
      for(const auto* name:{"Y-","e-"})near(amount(r,name)/ion,.5,1e-8,"mixed carrier anion");
      near((amount(r,"Y-")+amount(r,"e-"))/amount(r,"X+"),1,1e-8,"mixed carrier charge");
    }
    near(r.pressure_Pa/pressure,1,1e-9,"mixed carrier pressure");
    near(r.properties.ideal_gas_volume_m3/v,1,1e-9,"mixed carrier volume");
    check(r.ionized==ionized && r.max_kkt_residual<=1e-8,"mixed gas equilibrium");
  }
  // FIX removes neutral X. Only X+ and e- can carry the remaining
  // charge pair. At RT/V=P0 their activities equal their mole amounts.
  // With Y2 as the sole Y carrier, three moles of Y atoms supply 1.5
  // moles of gas regardless of the standard potential of the dimer.
  for(bool volume:{false,true})for(int solid:{0,1,2})for(bool dimer:{false,true}) {
    const bool saturated=solid==2;
    const double ion=saturated?.5:1.;
    const auto* carrier=dimer?"Y2":"Y";
    const double y=dimer?1.5:1.;
    const double pressure=(.25+y+2*ion)*standard_pressure;
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"}, {"X+",{1},false,{},true,80,"synthetic",1},
      {carrier,{0,dimer?2.:1.},false,{},true,dimer?120.:0.,"synthetic"},
      {"e-",{},false,{},true,-60,"synthetic",-1},
      {"X(s)",{1},true,{},true,saturated?20-2*std::log(2.):40,"synthetic"}};
    Request req{1000,volume?0.:pressure,{1.25,dimer?3.:1.},{"X+",carrier,"e-"},true};
    const double v=gas_constant*req.temperature_K/standard_pressure;
    if(volume)req.volume_m3=v;
    if(solid)req.candidates.push_back("X(s)");
    req.fixed_species={{"X",.25}};
    const auto r=solve(req,data);
    near(amount(r,"X"),.25,0,"fixed neutral atom");
    near(amount(r,"X+"),ion,1e-9,"remaining atomic ion");
    near(amount(r,"e-"),ion,1e-9,"balancing electron");
    near(amount(r,carrier),y,1e-9,"neutral carrier");
    if(solid)near(amount(r,"X(s)"),1-ion,1e-9,"equilibrium solid after FIX");
    for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"atomic ion and neutral carrier balance");
    near(r.charge_residual_mol,0,1e-10,"atomic ion charge");
    near(r.pressure_Pa/pressure,1,1e-9,"atomic ion pressure");
    near(r.properties.ideal_gas_volume_m3/v,1,1e-9,"atomic ion volume");
    check(r.ionized && r.max_kkt_residual<=1e-8,"atomic ion phase stability");
  }
  // FIX leaves X+ carrying ten atoms. At RT/V=P0 choose the remaining
  // potentials for one Y- and nine electrons. Starting with neutral Y
  // overestimates the octamer by more than fifty orders of magnitude.
  for(bool volume:{false,true})for(bool solid:{false,true}) {
    const double y=std::exp(-20.),pair=std::exp(-12.),cluster=std::exp(-40.);
    const double pressure=(20.25+y+pair+cluster)*standard_pressure;
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"}, {"X+",{1},false,{},true,132,"synthetic",1},
      {"Y",{0,1},false,{},true,20,"synthetic"}, {"Y2",{0,2},false,{},true,12,"synthetic"},
      {"Y8",{0,8},false,{},true,40,"synthetic"}, {"Y-",{0,1},false,{},true,std::log(9.)-18,"synthetic",-1},
      {"e-",{},false,{},true,-18,"synthetic",-1}, {"Y(s)",{0,1},true,{},true,5,"synthetic"}};
    Request req{1000,volume?0.:pressure,{10.25,1+y+2*pair+8*cluster},{"X+","Y","Y2","Y8","Y-","e-"},true};
    if(solid)req.candidates.push_back("Y(s)");
    req.fixed_species={{"X",.25}};
    if(volume)req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
    const auto r=solve(req,data);
    near(amount(r,"X"),.25,0,"prescribed neutral X");
    near(amount(r,"X+"),10,1e-9,"remaining X in cation");
    near(amount(r,"Y-"),1,1e-9,"anion inventory");
    near(amount(r,"e-"),9,1e-9,"remaining electrons");
    near(amount(r,"Y8")/cluster,1,1e-8,"neutral cluster activity");
    if(solid)near(amount(r,"Y(s)"),0,1e-10,"unsaturated anion vapor");
    near(r.charge_residual_mol,0,1e-10,"anion and electron charge balance");
    near(r.pressure_Pa/pressure,1,1e-9,"anion pressure");
    for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"anion element balance");
    check(r.max_kkt_residual<=1e-8,"anion equilibrium with neutral FIX");
  }
  // The neutral dimer carries the excess Y. When Y- is available it
  // carries nearly all the negative charge and the electron is a trace.
  // Choose RT/V=P0 and zero Y potential so its dimer amount is exactly 2.
  for(bool volume:{false,true})for(bool negative:{false,true}) {
    const double y=std::exp(-45.),electron=negative?std::exp(-65.):1.;
    const double pressure=(4.25+y)*standard_pressure;
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"}, {"X+",{1},false,{},true,132,"synthetic",1},
      {"Y",{0,1},false,{},true,45,"synthetic"}, {"Y2",{0,2},false,{},true,-std::log(2.),"synthetic"},
      {"Y-",{0,1},false,{},true,-65,"synthetic",-1}, {"e-",{},false,{},true,0,"synthetic",-1}};
    Request req{1000,volume?0.:pressure,{1.25,5+y-electron},{"X+","Y","Y2","e-"},true};
    if(negative)req.candidates.push_back("Y-");
    req.fixed_species={{"X",.25}};
    if(volume)req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
    const auto r=solve(req,data);
    near(amount(r,"X+"),1,1e-9,"residual cation after FIX");
    near(amount(r,"Y")/y,1,1e-8,"neutral atom trace");
    near(amount(r,"Y2"),2,1e-9,"neutral dimer");
    near(amount(r,"e-")/electron,1,1e-8,"electron fraction after anion binding");
    if(negative)near(amount(r,"Y-"),1-electron,1e-9,"anion limited by charge");
    near(r.charge_residual_mol,0,1e-10,"neutral dimer charge");
    near(r.pressure_Pa/pressure,1,1e-9,"neutral dimer pressure");
    for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"neutral dimer element balance");
    check(r.max_kkt_residual<=1e-8,"neutral dimer equilibrium");
  }
}

static void binary_condensed_tv_tests() {
  // With XY(s) and a fixed Y-, charge cancellation gives n_X + n_e = n_Y.
  // Choose potentials of zero and a vapor scale equal to the fixed amount.
  // Both neutral vapors are smaller than an ulp of the total inventory.
  for(bool volume:{false,true}) {
    const double fixed=1e-5,weight=std::exp(-30.),trace=fixed*weight;
    const std::vector<Species> data{
      {"X",{1},false,{},true,30,"synthetic"}, {"Y",{0,1},false,{},true,30-std::log(2.),"synthetic"},
      {"X+",{1},false,{},true,-std::log1p(weight),"synthetic",1},
      {"Y-",{0,1},false,{},true,0,"synthetic",-1}, {"e-",{},false,{},true,30,"synthetic",-1},
      {"XY(s)",{1,1},true,{},true,0,"synthetic"}};
    const double p=standard_pressure*(2+5*weight);
    Request req{1000,volume?0:p,{1,1},{"X","Y","X+","e-","XY(s)"},true};
    if(volume)req.volume_m3=fixed*gas_constant*req.temperature_K/standard_pressure;
    req.fixed_species={{"Y-",fixed}};
    const auto r=solve(req,data);
    near(amount(r,"X")/trace,1,1e-8,"fixed ion neutral X trace");
    near(amount(r,"Y")/trace,2,1e-8,"fixed ion neutral Y trace");
    near(amount(r,"e-")/trace,1,1e-8,"fixed ion electron trace");
    near(amount(r,"X+")/fixed,1+weight,1e-9,"fixed ion cation");
    near(amount(r,"Y-"),fixed,0,"fixed ion anion");
    near(amount(r,"XY(s)"),1-fixed-2*trace,1e-10,"fixed ion condensate amount");
    near(r.pressure_Pa/p,1,1e-9,"fixed ion total pressure");
    check(r.ionized && r.max_kkt_residual<=1e-8,"fixed ion saturation");
  }
  for(bool ion:{false,true})for(bool second:{false,true})for(int diluents:{0,1,2}) {
    // At fixed V, n_i=A*exp(a_i.lambda+q_i*psi-g_i/RT). No XY gas
    // participates. With XY(s) alone the X and Y vapor inventories match.
    const double gy=57-(ion?std::log(2.):0.);
    std::vector<Species> data{
      {"X",{1,0},false,{},true,58,"synthetic"}, {"Y",{0,1},false,{},true,gy,"synthetic"},
      {"X(s)",{1,0},true,{},true,0,"synthetic"}, {"Y(s)",{0,1},true,{},true,0,"synthetic"},
      {"XY(s)",{1,1},true,{},true,-5,"synthetic"}, {"X2Y(s)",{2,1},true,{},true,second?-8.:0.,"synthetic"}};
    if(ion) {
      data.push_back({"X+",{1,0},false,{},true,64,"synthetic",1});
      data.push_back({"e-",{},false,{},true,54-std::log(1.+diluents),"synthetic",-1});
    }
    Request req{1500,0,{1,1},{},ion,.25};
    // XY fixes lambda_X+lambda_Y=-5. When present, X2Y fixes
    // 2*lambda_X+lambda_Y=-8. Each diluent shares lambda_X and the
    // X+ ion potential. The electron weight scales with the cation count.
    const double a=*req.volume_m3*standard_pressure/(gas_constant*req.temperature_K);
    const double lx=second?-3.:-2.,ly=-5-lx;
    const double x=a*std::exp(lx-58),y=a*std::exp(ly-gy);
    const double z=ion?a*std::exp((lx-64-54)/2):0.;
    const double trace=second?y-x-z:0.;
    const double ar=a*std::exp(lx),he=ar/2,electrons=(1+diluents)*z;
    const auto add_diluent=[&](const std::string& name,double neutral,double g) {
      ElementVector atoms{};
      const auto element=*element_index(name);
      atoms[element]=1;
      req.element_moles[element]=neutral+z;
      data.push_back({name,atoms,false,{},true,g,"synthetic"});
      if(ion)data.push_back({name+"+",atoms,false,{},true,64,"synthetic",1});
    };
    if(diluents>=1)add_diluent("Ar",ar,0);
    if(diluents==2)add_diluent("He",he,std::log(2.));
    // In either order, inactive polymorphs must not exhaust the phase
    // search before it reaches the stable XY phase.
    if(!second && !ion && diluents==1)for(int k=0;k<48;++k)
      data.push_back({"XY_"+std::to_string(k),{1,1},true,{},true,1.+k,"synthetic"});
    for(const auto& s:data)req.candidates.push_back(s.name);
    const double gas=x+y+2*electrons+(diluents>=1?ar:0.)+(diluents==2?he:0.);
    for(int order=0;order<2;++order) {
      const auto r=solve(req,data);
      check(r.ionized==ion && r.max_kkt_residual<=1e-8,"binary TV phase stability");
      near(amount(r,"X")/x,1,1e-8,"binary TV X vapor");
      near(amount(r,"Y")/y,1,1e-8,"binary TV Y vapor");
      if(diluents>=1)near(amount(r,"Ar")/ar,1,1e-9,"binary TV Ar inventory");
      if(diluents==2)near(amount(r,"He")/he,1,1e-9,"binary TV He inventory");
      if(ion) {
        near(amount(r,"X+")/z,1,1e-8,"binary TV X+ vapor");
        if(diluents>=1)near(amount(r,"Ar+")/z,1,1e-8,"binary TV Ar+");
        if(diluents==2)near(amount(r,"He+")/z,1,1e-8,"binary TV He+");
        near(amount(r,"e-")/electrons,1,1e-8,"binary TV electron");
        double charge=0;
        for(const auto& item:r.amounts)charge+=item.moles*item.charge;
        near(charge/electrons,0,1e-8,"binary TV carrier charge");
        near(r.charge_residual_mol/electrons,0,1e-8,"binary TV charge");
      }
      near(amount(r,"X(s)"),0,0,"binary TV inactive X");
      near(amount(r,"Y(s)"),0,0,"binary TV inactive Y");
      near(amount(r,"XY(s)"),1-y-trace,1e-10,"binary TV bulk solid");
      near(amount(r,"X2Y(s)"),trace,1e-8*trace,"binary TV trace solid");
      // Subtract the balances symbolically before the bulk phase hides the vapor.
      near((amount(r,"X")+(ion?amount(r,"X+"):0.)+amount(r,"X2Y(s)"))/amount(r,"Y"),
           1,1e-8,"binary TV projected balance");
      near(r.pressure_Pa/(standard_pressure*gas/a),1,1e-8,"binary TV vapor pressure");
      near(r.properties.ideal_gas_volume_m3,*req.volume_m3,1e-10,"binary TV volume");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
  }
}
static void ternary_saturation_tests() {
  // At V=2 RT/P0 the gases X, Y, Z and XZ contain 2, 1, .5 and .5 mol.
  // X+ adds .5 mol, balanced by .25 mol each of Y- and electrons.
  // The gas has a strictly positive X-Y excess, so TP fixes its amount
  // when XY(s) and Z(s) are the only active condensates.
  for(bool ion:{false,true})for(bool tv:{false,true})for(bool third:{false,true}) {
    if(third && !tv)continue;
    constexpr double lx=.5,ly=-.5,lz=-1,psi=.25;
    const double q=ion?.25:0.,extra=third?.75:0.,gas_moles=4+4*q;
    std::vector<Species> data{
      {"X",{1},false,{},true,lx,"synthetic"},
      {"Y",{0,1},false,{},true,ly-std::log(.5),"synthetic"},
      {"Z",{0,0,1},false,{},true,lz-std::log(.25),"synthetic"},
      {"XZ",{1,0,1},false,{},true,lx+lz-std::log(.25),"synthetic"},
      {"XY(s)",{1,1},true,{},true,lx+ly,"synthetic"},
      {"Z(s)",{0,0,1},true,{},true,lz,"synthetic"},
      {"X(s)",{1},true,{},true,third?lx:lx+2,"synthetic"}};
    if(ion) {
      data.push_back({"X+",{1},false,{},true,lx+psi-std::log(.25),"synthetic",1});
      data.push_back({"Y-",{0,1},false,{},true,ly-psi-std::log(.125),"synthetic",-1});
      data.push_back({"e-",{},false,{},true,-psi-std::log(.125),"synthetic",-1});
    }
    Request req{1500,tv?0.:standard_pressure*gas_moles/2,{4.5+2*q+extra,3+q,2.5},{},ion};
    if(tv)req.volume_m3=2*gas_constant*req.temperature_K/standard_pressure;
    std::vector<const Species*> gases,solids;
    std::vector<double> gas_g,solid_g;
    for(const auto& s:data) {
      req.candidates.push_back(s.name);
      (s.condensed?solids:gases).push_back(&s);
      (s.condensed?solid_g:gas_g).push_back(s.synthetic_g_rt);
    }
    const auto candidate=[&](unsigned limit) {
      return detail::ternary_saturation(req,{0,1,2},{gases,gas_g},{solids,solid_g},limit);
    };
    check(!candidate(0),"ternary saturation ignored iteration limit");
    const auto state=candidate(1000);
    check(state && state->potentials.size()==3 && state->solids.size()==(third?3u:2u),
          "ternary saturation phase count");
    near(std::exp(state->log_gas_moles),gas_moles,1e-10,"ternary vapor amount");
    near(state->potentials[0],lx,1e-10,"ternary X potential");
    near(state->potentials[1],ly,1e-10,"ternary Y potential");
    near(state->potentials[2],lz,1e-10,"ternary Z potential");
    near(state->charge_potential,ion?psi:0.,1e-10,"ternary charge potential");
    std::vector<double> amounts(solids.size());
    for(const auto& [index,n]:state->solids) {
      check(index<amounts.size() && n>0,"invalid ternary condensate");
      amounts[index]=n;
    }
    near(amounts[0],2,1e-10,"ternary XY solid");
    near(amounts[1],1.5,1e-10,"ternary Z solid");
    near(amounts[2],extra,third?1e-10:0.,"ternary X solid");
  }
  // The root at exactly zero must not consume the whole bisection budget.
  Request req{1000,0,{2,2,2},{}};
  req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
  const Species x{"X",{1}},y{"Y",{0,1}},z{"Z",{0,0,1}};
  const Species xy{"XY(s)",{1,1},true},yz{"YZ(s)",{0,1,1},true};
  const Species zs{"Z(s)",{0,0,1},true},ys{"Y(s)",{0,1},true};
  const auto zero=detail::ternary_saturation(req,{0,1,2},{{&x,&y},{0,0}},{{&xy,&zs},{0,0}},32);
  check(zero && zero->solids.size()==2 && zero->iterations<32,"ternary zero root");
  near(std::exp(zero->log_gas_moles),2,1e-12,"ternary zero root gas");
  // At the three-solid intersection the vapor consumes more Y than X+Z.
  // Rounding its individual contributions into the bulk inventory would
  // reverse the sign and accept a fictitious positive Y(s) phase.
  req.element_moles={1,2,1};
  const auto trace=detail::ternary_saturation(req,{0,1,2},
      {{&x,&y,&z},{-std::log(1e-17),-std::log(1e-16),-std::log(7e-17)}},
      {{&yz,&xy,&ys},{0,0,0}},1000);
  check(trace && trace->solids.size()==2 && trace->potentials[1]<0,"spurious third phase");
  near(trace->potentials[1],.5*std::log(.8),1e-12,"trace vapor projection");
  // One ULP of excess Y in the feed changes the composition of a vapor
  // containing about 1e-14 mole per element by a measurable amount.
  const Species xyz{"XYZ(s)",{1,1,1},true};
  req.element_moles={1,std::nextafter(1.,2.),1};
  const double g=-std::log(1e-14);
  const auto single=detail::ternary_saturation(req,{0,1,2},
      {{&x,&y,&z},{g,g,g}},{{&xyz},{0}},1000);
  check(single && single->solids.size()==1,"congruent ternary vapor");
  const auto& lambda=single->potentials;
  near((std::exp(lambda[1]-g)-std::exp(lambda[0]-g))/(req.element_moles[1]-1),
       1,1e-8,"congruent trace excess");
  near(lambda[2],lambda[0],1e-10,"congruent X and Z vapor");
  // At fixed pressure the excess Y fixes the vapor amount. X and Z
  // each have mole fraction 1/4 and Y has 1/2, so n_g = 4*(Y-X).
  {
    Request pressure{1000,standard_pressure,req.element_moles,{}};
    const auto candidate=[&](unsigned limit,double other=.1) {
      return detail::ternary_saturation(pressure,{0,1,2},
          {{&x,&y,&z},{std::log(4.),std::log(2.),std::log(4.)}},{{&xyz,&ys},{0,other}},limit);
    };
    check(!candidate(1),"trace vapor ignored iteration limit");
    const auto sat=candidate(1000);
    check(sat && sat->solids.size()==1,"missing ternary vapor at fixed pressure");
    near(std::exp(sat->log_gas_moles)/(pressure.element_moles[1]-1),4.,1e-8,"amount of saturated vapor");
    for(double mu:sat->potentials)near(mu,0.,1e-9,"trace vapor potentials");
    // Y(s) may be favored at a trial volume. It must be strictly
    // unfavorable at the specified pressure for the single-phase answer.
    check(!candidate(1000,-.1),"ignored a more stable condensate at the requested pressure");
    pressure.element_moles[1]=1;
    check(!candidate(1000),"invented a vapor amount without a projected excess");
  }
  // Neither abundant molecule contributes to the X-2Y+Z balance.
  const Species xxy{"X2Y",{2,1}},yzz{"YZ2",{0,1,2}};
  req.element_moles={1,1,1};
  const auto hidden=detail::ternary_saturation(req,{0,1,2},
      {{&xxy,&yzz,&x,&y},{2,2,90,180}},{{&xyz},{0}},1000);
  check(hidden && hidden->solids.size()==1,"congruent trace projection");
  near(hidden->potentials[0]-hidden->potentials[1]+90,std::log(2.),1e-9,
       "two abundant gases hid the X-2Y+Z trace balance");

  // The vapor has the exact composition of one phase. Its projection
  // onto the normal of the two phases cannot supply a third phase.
  const Species vapor{"X3Y7",{3,7}},u{"X3Y7(s)",{3,7},true},v{"YZ.1(s)",{0,1,.1},true};
  req.element_moles={3,8,.1};
  const auto fractional=detail::ternary_saturation(req,{0,1,2},
      {{&vapor},{2}},{{&v,&u,&zs},{0,0,0}},1000);
  check(!fractional || fractional->solids.size()==2,"fractional stoichiometry invented a condensate");

  // X, Y and Z each have one mole of vapor at V=RT/P0. Two more
  // elements supply gas only. The first is also the only positive ion.
  const Species w{"W",{0,0,0,1}},r{"R",{0,0,0,0,1}};
  const Species wp{"W+",w.atoms,false,{},true,0,"synthetic",1};
  const Species electron{"e-",{},false,{},true,0,"synthetic",-1};
  for(bool tv:{true,false})for(bool ion:{false,true}) {
    const double psi=ion?-.2:0.,moles=6.25+(ion?.5:0.);
    Request mix{1000,tv?0.:moles*standard_pressure,{3,3,4,2,1.25},{},ion};
    if(tv)mix.volume_m3=gas_constant*mix.temperature_K/standard_pressure;
    std::vector<const Species*> gases{&x,&y,&z,&w,&r};
    std::vector<double> g{0,0,0,.3-std::log(ion?1.5:2.),-.4-std::log(1.25)};
    if(ion) {
      gases.push_back(&wp);g.push_back(.3+psi-std::log(.5));
      gases.push_back(&electron);g.push_back(-psi-std::log(.5));
    }
    const auto candidate=[&](unsigned limit) {
      return detail::ternary_saturation(mix,{3,0,4,1,2},{gases,g},{{&xy,&zs},{0,0}},limit);
    };
    check(!candidate(0),"diluted ternary ignored iteration limit");
    const auto state=candidate(1000);
    check(state && state->solids.size()==2 && state->potentials.size()==5,"diluted ternary phases");
    near(std::exp(state->log_gas_moles),moles,1e-10,"diluted ternary amount");
    near(state->charge_potential,psi,1e-10,"carrier charge balance");
    near(state->potentials[0],.3,1e-10,"ionizable carrier potential");
    near(state->potentials[2],-.4,1e-10,"second carrier potential");
    for(const auto& [i,n]:state->solids)near(n,i==0?2.:3.,1e-10,"diluted phase amount");
    // A molecule containing W couples it to X, so W cannot be removed.
    const Species wx{"WX",{1,0,0,1}};
    gases.push_back(&wx);g.push_back(4);
    check(!candidate(1000),"mixed molecule was treated as independent gas");
  }
  // An excess of X is carried by vapor. The difference between the Y
  // and Z vapors is too small to represent next to the bulk XYZ solid.
  // The remaining Z must be a positive trace, not the rounding residue
  // of subtracting the X vapor from the feed.
  const Request excess{1000,0,{3,2,2,1},{},false,gas_constant*1000/standard_pressure};
  const auto enriched=detail::ternary_saturation(excess,{0,1,2,3},
      {{&x,&y,&z,&w},{0,100,100+std::log(2.),0}},{{&xyz,&zs},{0,0}},1000);
  check(enriched && enriched->solids.size()==2,"missing phase with excess gas");
  for(const auto& [i,n]:enriched->solids) {
    if(i==0)near(n,2.,1e-10,"enriched bulk phase");
    else near(n/std::exp(-100.),.5,1e-9,"enriched trace phase");
  }
  const Request undiluted{1000,0,{3,2,2},{},false,gas_constant*1000/standard_pressure};
  const auto undiluted_trace=detail::ternary_saturation(undiluted,{0,1,2},
      {{&x,&y,&z},{0,100,100+std::log(2.)}},{{&xyz,&zs},{0,0}},1000);
  check(undiluted_trace && undiluted_trace->solids.size()==2,"missing trace phase without a carrier");
  for(const auto& [i,n]:undiluted_trace->solids) {
    if(i==0)near(n,2.,1e-10,"undiluted bulk phase");
    else near(n/std::exp(-100.),.5,1e-9,"undiluted trace phase");
  }
  // At fixed P nearly all the gas is X. Eliminate it before resolving
  // the Y-Z difference. The tiny Z(s) amount remains positive.
  const Request enriched_tp{1000,standard_pressure,{std::nextafter(1.,2.),1,1},{}};
  const auto tiny=detail::ternary_saturation(enriched_tp,{0,1,2},
      {{&x,&y,&z},{0,100,100+std::log(2.)}},{{&xyz,&zs},{0,0}},1000);
  check(tiny && tiny->solids.size()==2,"missing trace phase at fixed pressure");
  for(const auto& [i,n]:tiny->solids)if(i==1)
    near(n/((enriched_tp.element_moles[0]-1)*std::exp(-100.)),.5,1e-8,"trace phase lost to X vapor");
  const auto alone=detail::ternary_saturation(excess,{0,1,2,3},
      {{&x,&y,&z,&w},{0,100,100,0}},{{&xyz},{0}},1000);
  check(alone && alone->solids.size()==1,"missing single phase with excess gas");
  near(alone->solids.front().second,2.,1e-10,"single phase amount with excess gas");
  // The linear initial estimate must select the competing mixed phases.
  // Feed = 2 XY(s) + 3 YZ(s) + 4 Y(s) + 5 W(g).
  const Request rich{1000,standard_pressure,{2,9,3,5},{}};
  const auto seed=detail::condensed_gas_seed(rich,{0,1,2,3},{{&x,&y,&z,&w},{0,0,0,0}},
                                             {{&xy,&yz,&ys},{-40,-50,-15}},1000);
  check(seed && seed->solids.size()==3,"phase seed missing solids");
  near(std::exp(seed->log_gas_moles),5.,1e-10,"phase seed gas");
  for(const auto& [i,n]:seed->solids)near(n,i+2.,1e-10,"linear phase inventory");
  // Three active solids and no carrier. At V = RT/(2 P0), X, Y, Z
  // have .125, .25, .375 mol of vapor. The rest is W and its ions.
  const Species ws{"W(s)",w.atoms,true};
  // Two saturated phases, four coupled elements. After either phase
  // is eliminated the three remaining inventories are proportional.
  const Species wyz{"WYZ(s)",{0,1,1,1},true};
  const Request two{1000,0,{2,5,5,3},{},false,gas_constant*1000/standard_pressure};
  const auto only_two=detail::ternary_saturation(two,{0,1,2,3},
      {{&x,&y,&z,&w},{std::log(8.),std::log(4.),std::log(4.),std::log(8.)}},
      {{&xyz,&wyz},{0,0}},1000,true);
  check(only_two && only_two->solids.size()==2,"two projected phases in a restricted catalog");
  const auto pair=detail::ternary_saturation(two,{0,1,2,3},
      {{&x,&y,&z,&w},{std::log(8.),std::log(4.),std::log(4.),std::log(8.)}},
      {{&xyz,&wyz,&ws},{0,0,4}},1000,true);
  check(pair && pair->solids.size()==2 && pair->potentials.size()==4,"two projected phases");
  near(std::exp(pair->log_gas_moles),.75,1e-10,"projected vapor over two phases");
  for(double mu:pair->potentials)near(mu,0.,1e-10,"two-phase potential");
  for(const auto& [i,n]:pair->solids) {
    check(i<2,"unexpected third phase");
    near(n,1.875+i,1e-10,"two-phase inventory");
  }
  // Both disjoint compounds have exact feed ratios. The vapor carries
  // 1/4 mol of each exchange product and 1/8 mol of each free atom.
  const Species zw{"ZW(s)",{0,0,1,1},true},xw{"XW",{1,0,0,1}},yz_gas{"YZ",{0,1,1}};
  const Request salts{1000,0,{2,2,3,3},{},false,gas_constant*1000/standard_pressure};
  const auto exchange=detail::ternary_saturation(salts,{0,1,2,3},
      {{&x,&y,&z,&w,&xw,&yz_gas},{std::log(8.),std::log(8.),std::log(8.),std::log(8.),std::log(4.),std::log(4.)}},
      {{&xy,&zw},{0,0}},1000,true);
  check(exchange && exchange->solids.size()==2,"missing disjoint salt phases");
  near(std::exp(exchange->log_gas_moles),1.,1e-10,"salt exchange vapor amount");
  for(double mu:exchange->potentials)near(mu,0.,1e-10,"salt exchange potential");
  for(const auto& [i,n]:exchange->solids)near(n,1.625+i,1e-10,"disjoint salt inventory");
  // Only H2 carries hydrogen in the vapor, but the trace balance
  // O - 2 C - H/2 must retain hydrogen when H2O(s) is saturated.
  const std::vector<Species> split{
    {"C",{1},false,{},true,100,"synthetic"},
    {"H2",{0,2},false,{},true,100-std::log(2.),"synthetic"},
    {"O2",{0,0,2},false,{},true,100-std::log(2.),"synthetic"},
    {"CO2",{1,0,2},false,{},true,0,"synthetic"},
    {"H2O(s)",{0,2,1},true,{},true,0,"synthetic"}};
  const Request feed{1000,0,{1,2,3},{"C","H2","O2","CO2","H2O(s)"},false,gas_constant*1000/standard_pressure};
  const auto separated=solve(feed,split);
  near(amount(separated,"CO2"),1.,1e-10,"bulk gas");
  near(amount(separated,"H2O(s)"),1.,1e-10,"bulk solid");
  for(const char* name:{"H2","O2"})near(amount(separated,name)/std::exp(-100.),2.,1e-8,"balanced trace gas");
  near(amount(separated,"C")/std::exp(-100.),1.,1e-8,"balanced atomic trace");
  for(bool tv:{true,false})for(bool ion:{false,true}) {
    const double moles=ion?2.25:1.75;
    Request mix{1000,tv?0.:2*moles*standard_pressure,{2.125,9.25,3.375,1},{},ion};
    if(tv)mix.volume_m3=.5*gas_constant*mix.temperature_K/standard_pressure;
    std::vector<const Species*> gases{&x,&y,&z,&w};
    std::vector<double> g{-std::log(.25),-std::log(.5),-std::log(.75),ion?0.:-std::log(2.)};
    if(ion) {
      gases.push_back(&wp);g.push_back(0);
      gases.push_back(&electron);g.push_back(0);
    }
    const auto state=detail::ternary_saturation(mix,{0,1,2,3},{gases,g},
        {{&xy,&yz,&ys,&ws},{0,0,0,4}},1000,true);
    check(state && state->potentials.size()==4 && state->solids.size()==3,"projected solids without a carrier");
    near(std::exp(state->log_gas_moles),moles,1e-10,"projected gas without a carrier");
    for(double mu:state->potentials)near(mu,0.,1e-10,"reconstructed potential");
    for(const auto& [i,n]:state->solids) {
      check(i<3,"unexpected W condensate");
      near(n,i+2.,1e-10,"projected condensate amount");
    }
  }
}
static void paired_metal_condensate_tests() {
  // At equal X:Y the saturated vapor pressure is 0.98 P0. A small
  // excess forces a nonzero gas phase at P0. Its amount is determined
  // by nX - nY = excess and yX*yY = 0.49^2.
  {
    const Species x{"X",{1},false,{},true,0,"synthetic"};
    const Species y{"Y",{0,1},false,{},true,0,"synthetic"};
    const Species xy{"XY(s)",{1,1},true,{},true,2*std::log(.49),"synthetic"};
    const std::vector<const Species*> gas{&x,&y},solid{&xy};
    const std::vector<double> gas_g{0,0},solid_g{2*std::log(.49)};
    for(bool reverse:{false,true})for(double extra:{1e-8,1e-14}) {
      Request req{1500,standard_pressure,{1,1},{"X","Y","XY(s)"}};
      req.element_moles[reverse?1:0]+=extra;
      const double excess=req.element_moles[0]-req.element_moles[1];
      const double total=std::abs(excess)/std::sqrt(1-.98*.98);
      const auto saturated=detail::binary_saturation(req,{0,1},{gas,gas_g},{solid,solid_g},1000);
      check(saturated && saturated->solids.size()==1,"trace excess near saturation plateau");
      near(std::exp(saturated->log_gas_moles)/total,1,1e-8,"saturated gas inventory");
      near(saturated->solids[0].second,1-.5*(total-std::abs(excess)),1e-12,"saturated solid inventory");
      const auto solved=solve(req,{x,y,xy});
      near((amount(solved,"X")-amount(solved,"Y"))/excess,1.,1e-8,"binary excess in final vapor");
      near((amount(solved,"X")+amount(solved,"Y"))/total,1.,1e-8,"binary vapor after phase selection");
    }
  }
  // The two saturated metals alone already supply P0. Even a trace of
  // inert gas precludes coexistence of both solids at that pressure.
  {
    const Species x{"X",{1},false,{},true,0,"synthetic"};
    const Species y{"Y",{0,1},false,{},true,0,"synthetic"};
    const Species inert{"Z",{0,0,1},false,{},true,0,"synthetic"};
    const double g=std::log(.5);
    const Species xs{"X(s)",{1},true,{},true,g,"synthetic"};
    const Species ys{"Y(s)",{0,1},true,{},true,g,"synthetic"};
    const std::vector<const Species*> gas{&x,&y,&inert},solid{&xs,&ys};
    const std::vector<double> gas_g{0,0,0},solid_g{g,g};
    Request req{1500,standard_pressure,{1,1,1e-12},{"X","Y","Z","X(s)","Y(s)"}};
    check(!detail::binary_saturation(req,{0,1,2},{gas,gas_g},{solid,solid_g},1000),
          "trace gas above saturation pressure accepted");
  }
  // With equal X and Y inventories at saturation the pressure is unchanged
  // as XY evaporates. Even one active phase can make n_g indeterminate.
  {
    const Species x{"X",{1},false,{},true,0,"synthetic"};
    const Species y{"Y",{0,1},false,{},true,0,"synthetic"};
    const Species xy{"XY(s)",{1,1},true,{},true,-4,"synthetic"};
    const std::vector<const Species*> gas{&x,&y},solid{&xy};
    const std::vector<double> gas_g{0,0},solid_g{-4};
    Request req{1500,2*standard_pressure*std::exp(-2.),{1,1},{"X","Y","XY(s)"}};
    check(!detail::binary_saturation(req,{0,1},{gas,gas_g},{solid,solid_g},1000),
          "indeterminate saturated vapor amount");
    req.element_moles[0]+=1e-6;
    check(!detail::binary_saturation(req,{0,1},{gas,gas_g},{solid,solid_g},1000),
          "almost proportional vapor at an unattainable saturation pressure");
    req.element_moles[0]=1;
    req.volume_m3=.1;req.pressure_Pa=0;
    check(detail::binary_saturation(req,{0,1},{gas,gas_g},{solid,solid_g},1000).has_value(),
          "volume must determine the vapor amount");
  }
  for(bool ion:{false,true})for(bool second:{false,true})for(bool saturated:{false,true}) {
    const double gy=57-(ion?std::log(2.):0.);
    ElementVector argon{};const auto ar=*element_index("Ar");argon[ar]=1;
    std::vector<Species> data{
      {"Ar",argon,false,{},true,0,"synthetic"},
      {"X",{1},false,{},true,58,"synthetic"}, {"Y",{0,1},false,{},true,gy,"synthetic"},
      {"XY(s)",{1,1},true,{},true,-5,"synthetic"}, {"X(s)",{1},true,{},true,second?-3.:0.,"synthetic"},
      {"Z",{0,0,1},false,{},true,1,"synthetic"}, {"Z2",{0,0,2},false,{},true,2,"synthetic"},
      {"Z(s)",{0,0,1},true,{},true,-1,"synthetic"}};
    if(ion) {
      data.push_back({"X+",{1},false,{},true,64,"synthetic",1});
      data.push_back({"e-",{},false,{},true,54,"synthetic",-1});
    }
    // XY pins lx+ly=-5. Without X(s), X and X+ together balance Y.
    // Choose the Z inventory from its vapor and an optional solid excess.
    constexpr double volume=.25,temperature=1500,carrier=1.5;
    const double a=volume*standard_pressure/(gas_constant*temperature);
    const double lx=second?-3.:-2.,lz=saturated?-1.:-2.;
    const double x=a*std::exp(lx-58),y=a*std::exp(-5-lx-gy),q=ion?a*std::exp((lx-118)/2):0.;
    const double z=a*std::exp(lz-1),z2=a*std::exp(2*lz-2);
    const double trace=second?y-x-q:0.,solid=saturated?.4:0.;
    const double pressure=standard_pressure*(carrier+x+y+2*q+z+z2)/a;
    Request req{temperature,0,{1,1,z+2*z2+solid},{},ion,volume};
    req.element_moles[ar]=carrier;
    for(const auto& s:data)req.candidates.push_back(s.name);
    for(bool tv:{true,false}) {
      if(!tv){req.volume_m3.reset();req.pressure_Pa=pressure;}
      const auto r=solve(req,data);
      check(r.ionized==ion && r.max_kkt_residual<=1e-8,"paired metal phase stability");
      near(amount(r,"X")/x,1,1e-8,"paired metal X vapor");
      near(amount(r,"Y")/y,1,1e-8,"paired metal Y vapor");
      if(ion) {
        near(amount(r,"X+")/q,1,1e-8,"paired metal cation");
        near(amount(r,"e-")/q,1,1e-8,"paired metal electron");
      }
      near(amount(r,"XY(s)"),1-y,1e-10,"paired bulk phase");
      near(amount(r,"X(s)"),trace,1e-8*trace,"paired trace phase");
      near(amount(r,"Z")/z,1,1e-8,"metal monomer");
      near(amount(r,"Z2")/z2,1,1e-8,"metal dimer");
      near(amount(r,"Z(s)"),solid,saturated?1e-9:0.,"metal condensate");
      near(amount(r,"Ar"),carrier,1e-9,"paired metal carrier");
      near(r.pressure_Pa/pressure,1,1e-9,"paired metal pressure");
      near(r.properties.ideal_gas_volume_m3,volume,1e-9,"paired metal volume");
    }
  }
}
static void inactive_binary_condensate_tests() {
  // At V=RT/P0 each partial pressure in units of P0 equals its mole count.
  // XY carries one mole of each element, leaving X + X+ = Y = t in the gas.
  // Both solids have strictly positive reduced potentials.
  constexpr double t=1e-9,s=60,temperature=1000;
  const double volume=gas_constant*temperature/standard_pressure;
  for(bool ion:{false,true}) {
    const double q=ion?.5*t:0.,pressure=standard_pressure*(5+2*t+q);
    std::vector<Species> data{
      {"X",{1},false,{},true,-std::log(t-q),"synthetic"},
      {"Y",{0,1},false,{},true,-std::log(t),"synthetic"},
      {"XY",{1,1},false,{},true,0,"synthetic"},
      {"Ar",{0,0,1},false,{},true,-std::log(4.),"synthetic"},
      {"X(s)",{1},true,{},true,s,"synthetic"},
      {"XY2(s)",{1,2},true,{},true,2*s,"synthetic"}};
    if(ion) {
      data.push_back({"X+",{1},false,{},true,-std::log(q),"synthetic",1});
      data.push_back({"e-",{},false,{},true,-std::log(q),"synthetic",-1});
    }
    for(bool tv:{false,true}) {
      Request req{temperature,tv?0.:pressure,{1+t,1+t,4},{},ion};
      if(tv)req.volume_m3=volume;
      for(const auto& row:data)req.candidates.push_back(row.name);
      const auto r=solve(req,data);
      check(r.ionized==ion && r.max_kkt_residual<=1e-8,"inactive solids equilibrium");
      near(amount(r,"X")/(t-q),1,1e-8,"inactive solids X vapor");
      near(amount(r,"Y")/t,1,1e-8,"inactive solids Y vapor");
      if(ion) {
        near(amount(r,"X+")/q,1,1e-8,"inactive solids cation");
        near(amount(r,"e-")/q,1,1e-8,"inactive solids electron");
      }
      near(amount(r,"XY"),1,1e-10,"inactive solids dominant gas");
      near(amount(r,"Ar"),4,1e-10,"inactive solids carrier");
      near(amount(r,"X(s)"),0,0,"inactive X solid");
      near(amount(r,"XY2(s)"),0,0,"inactive XY2 solid");
      near(r.pressure_Pa/pressure,1,1e-10,"inactive solids pressure");
      near(r.properties.ideal_gas_volume_m3/volume,1,1e-10,"inactive solids volume");
      if(ion) {
        // Move the same pair outside the C/H/O system. The noble gas
        // has its own ratio equation and the electron balances X+.
        auto shifted=data;
        auto shift=[](ElementVector& atoms) {
          const auto old=atoms;
          atoms={};
          atoms[*element_index("Ge")]=old[0];
          atoms[*element_index("O")]=old[1];
          atoms[*element_index("Ar")]=old[2];
        };
        for(auto& row:shifted)shift(row.atoms);
        shift(req.element_moles);
        for(bool gas_only:{false,true}) {
          if(gas_only)req.candidates={"X","Y","XY","Ar","X+","e-"};
          const auto paired=solve(req,shifted);
          near(amount(paired,"X")/(t-q),1,1e-8,"coupled ionized vapor");
          near(amount(paired,"Y")/t,1,1e-8,"coupled neutral vapor");
          near(amount(paired,"e-")/q,1,1e-8,"coupled vapor electron");
          near(amount(paired,"X+")/q,1,1e-8,"coupled vapor cation");
          near(amount(paired,"Ar"),4,1e-10,"coupled vapor carrier");
        }
      }
    }
  }
}
static void stoichiometric_trace_condensate_tests() {
  // X(s) and X2Y(s) pin both element potentials at zero. Subtracting twice
  // the Y balance from the X balance gives n_X(s) = 2 n_Y - n_X - n_X+.
  constexpr double t=1e-13,temperature=1000;
  const double volume=gas_constant*temperature/standard_pressure;
  for(bool ion:{false,true}) {
    const double q=ion?.5*t:0.,pressure=standard_pressure*(4+3*t+q);
    std::vector<Species> data{
      {"X",{1},false,{},true,-std::log(t-q),"synthetic"},
      {"Y",{0,1},false,{},true,-std::log(2*t),"synthetic"},
      {"Ar",{0,0,1},false,{},true,-std::log(4.),"synthetic"},
      {"X(s)",{1},true,{},true,0,"synthetic"},
      {"X2Y(s)",{2,1},true,{},true,0,"synthetic"}};
    if(ion) {
      data.push_back({"X+",{1},false,{},true,-std::log(q),"synthetic",1});
      data.push_back({"e-",{},false,{},true,-std::log(q),"synthetic",-1});
    }
    for(bool tv:{false,true}) {
      Request req{temperature,tv?0.:pressure,{2,1,4},{},ion};
      if(tv)req.volume_m3=volume;
      for(const auto& row:data)req.candidates.push_back(row.name);
      const auto r=solve(req,data);
      check(r.ionized==ion && r.max_kkt_residual<=1e-8,"X2Y equilibrium");
      near(amount(r,"X")/(t-q),1,1e-8,"X2Y X vapor");
      near(amount(r,"Y")/(2*t),1,1e-8,"X2Y Y vapor");
      if(ion) {
        near(amount(r,"X+")/q,1,1e-8,"X2Y cation");
        near(amount(r,"e-")/q,1,1e-8,"X2Y electron");
      }
      near(amount(r,"Ar")/4,1,1e-10,"X2Y carrier");
      near(amount(r,"X(s)")/(3*t),1,1e-8,"X2Y trace solid");
      near(amount(r,"X2Y(s)")/(1-2*t),1,1e-14,"X2Y bulk solid");
      near(r.pressure_Pa/pressure,1,1e-10,"X2Y pressure");
      near(r.properties.ideal_gas_volume_m3/volume,1,1e-10,"X2Y volume");
    }
  }
}
static void trace_solid_in_molecular_vapor_tests() {
  // At zero potentials, n_Y=2t and n_X=t. Cancelling X2Y(g)
  // leaves n_X(s)=3t even below the precision of the bulk feed.
  for(double t:{1e-8,1e-26})for(bool tv:{false,true}) {
    const std::vector<Species> data{
      {"X",{1},false,{},true,-std::log(t),"synthetic"},
      {"Y",{0,1},false,{},true,-std::log(2*t),"synthetic"},
      {"X2Y",{2,1},false,{},true,-std::log(1-2*t),"synthetic"},
      {"X(s)",{1},true,{},true,0,"synthetic"},
      {"X2Y(s)",{2,1},true,{},true,10,"synthetic"}};
    Request req{1000,tv?0.:standard_pressure*(1+t),{2,1},{"X","Y","X2Y","X(s)","X2Y(s)"}};
    if(tv)req.volume_m3=gas_constant*1000/standard_pressure;
    // Omitting the inactive molecular solid must not change the result.
    for(bool listed:{true,false}) {
      if(!listed)req.candidates.pop_back();
      const auto r=solve(req,data);
      if(listed)near(amount(r,"X(s)")/(3*t),1,1e-8,"single trace solid in molecular vapor");
      near((amount(r,"X(s)")+amount(r,"X"))/(2*amount(r,"Y")),1,1e-8,"molecular trace balance");
      near(amount(r,"Y")/(2*t),1,1e-8,"molecular trace reference");
      near(amount(r,"X2Y"),1-2*t,1e-10,"molecular vapor amount");
      check((!listed || amount(r,"X2Y(s)")==0) && r.max_kkt_residual<=1e-8,"molecular vapor stability");
    }
  }
}
static void neutral_cluster_seed_tests() {
  // At P=p0 and with one mole of X, a disfavored dimer has
  // log(n_X2) = -g_X2/RT to within O(exp(-g_X2/RT)).
  for(double cost:{400.,6000.})for(bool tv:{false,true}) {
    const std::vector<Species> data{
      {"X",{1},false,{},true,0,"synthetic"},
      {"X2",{2},false,{},true,cost,"synthetic"}};
    Request req{1000,standard_pressure,{1},{"X","X2"}};
    if(tv) {req.pressure_Pa=0;req.volume_m3=gas_constant*1000/standard_pressure;}
    req.allow_negligible_traces=true;
    for(int order=0;order<2;++order) {
      const auto r=solve_with_iteration_limit(req,data,20);
      near(amount(r,"X"),1.,1e-10,"neutral cluster atom balance");
      near(r.pressure_Pa/standard_pressure,1.,1e-10,"neutral cluster pressure");
      check(r.max_kkt_residual<=1e-8,"neutral cluster stationarity");
      const auto& dimer=r.amounts[order?0:1];
      check(dimer.name=="X2" && dimer.trace==(cost==6000.),"wrong dimer trace status");
      near(dimer.trace ? dimer.log_trace_moles : std::log(dimer.moles),-cost,1e-9,"dimer chemical potential");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
    req.allow_negligible_traces=false;
    if(cost==6000.)rejects([&]{solve(req,data);},"strict mode accepted a dimer trace");
  }
}
static void multiple_solid_balance_tests() {
  // At zero potentials, the three oxides are saturated. Their common
  // oxygen balance must hold even when the vapor cannot change a unit
  // inventory by a single representable increment.
  constexpr double t=1e-30;
  const std::vector<Species> data{
    {"A",{1},false,{},true,-std::log(t),"synthetic"},
    {"B",{0,1},false,{},true,-std::log(2*t),"synthetic"},
    {"C",{0,0,1},false,{},true,-std::log(3*t),"synthetic"},
    {"D",{0,0,0,1},false,{},true,-std::log(6*t),"synthetic"},
    {"AD",{1,0,0,1},true,{},true,0,"synthetic"},
    {"BD",{0,1,0,1},true,{},true,0,"synthetic"},
    {"CD",{0,0,1,1},true,{},true,0,"synthetic"}};
  Request req{1000,0.,{1,1,1,3},{"A","B","C","D","AD","BD","CD"}};
  req.volume_m3=gas_constant*1000/standard_pressure;
  for(int order=0;order<2;++order) {
    const auto r=solve(req,data);
    near(amount(r,"A")/t,1,1e-8,"trace A");
    near(amount(r,"B")/t,2,1e-8,"trace B");
    near(amount(r,"C")/t,3,1e-8,"trace C");
    near(amount(r,"D")/t,6,1e-8,"trace D");
    near(r.pressure_Pa/(12*t*standard_pressure),1,1e-8,"three-solid vapor pressure");
    for(auto name:{"AD","BD","CD"})near(amount(r,name),1,1e-10,"bulk solid amount");
    std::reverse(req.candidates.begin(),req.candidates.end());
  }
  // With this exact feed, P at saturation does not specify the gas amount.
  req.volume_m3.reset();
  req.pressure_Pa=12*t*standard_pressure;
  rejects([&]{(void)solve(req,data);},"indeterminate gas amount at saturation");
  // A fixed carrier makes the free pressure depend on the amount of
  // vapor, even when the feed could be bound entirely in the solids.
  auto with_carrier=data;
  with_carrier.push_back({"F",{0,0,0,0,1},false,{},true,0,"synthetic"});
  req.pressure_Pa=standard_pressure;
  req.element_moles[4]=1;
  req.fixed_species={{"F",1.}};
  req.allow_negligible_traces=true;
  const auto pinned=solve(req,with_carrier);
  near(amount(pinned,"F"),1.,0.,"fixed carrier amount");
  near(amount(pinned,"A")/t,1.,1e-8,"trace A at fixed total pressure");
  near(amount(pinned,"D")/t,6.,1e-8,"trace D at fixed total pressure");
  for(double fraction:{.1,.4}) {
    // At 0.4 P not all three solids can coexist. Only C remains
    // saturated, at n_C/(1+1+2+n_C) = 0.4.
    const std::vector<Species> phases{
      {"A",{1},false,{},true,-std::log(fraction),"synthetic"},
      {"B",{0,1},false,{},true,-std::log(fraction),"synthetic"},
      {"C",{0,0,1},false,{},true,-std::log(fraction),"synthetic"},
      {"A(s)",{1},true,{},true,0,"synthetic"},
      {"B(s)",{0,1},true,{},true,0,"synthetic"},
      {"C(s)",{0,0,1},true,{},true,0,"synthetic"},
      with_carrier.back()};
    req.element_moles={1,2,4,0,1};
    req.candidates={"A","B","C","A(s)","B(s)","C(s)"};
    const auto r=solve(req,phases);
    near(amount(r,"F"),1.,0.,"carrier changed");
    near(amount(r,"A"),fraction==.1?1./7:1.,1e-8,"wrong saturated A");
    near(amount(r,"B"),fraction==.1?1./7:2.,1e-8,"wrong saturated B");
    near(amount(r,"C"),fraction==.1?1./7:8./3,1e-8,"wrong saturated C");
    near(amount(r,"C(s)"),fraction==.1?27./7:4./3,1e-8,"wrong amount of solid C");
  }
}
static void no_gas_tp_tests(const std::vector<Species>& data) {
  Species gas1{"Xg",{1,0,0,0},false,{},true,0,"synthetic"};
  Species gas2{"X2g",{2,0,0,0},false,{},true,0,"synthetic"};
  Species solid{"Xs",{1,0,0,0},true,{},true,-5,"synthetic"};
  Species solid2{"X2s",{2,0,0,0},true,{},true,-8,"synthetic"};
  std::vector<Species> species{gas1,gas2,solid,solid2};
  Request req{1000,100000,{2,0,0,0},{"Xg","X2g","Xs","X2s"}};
  auto r=solve(req,species);
  check(amount(r,"Xg")==0 && amount(r,"X2g")==0 && amount(r,"Xs")==2 && amount(r,"X2s")==0,"no-gas pure phase selection");
  near(r.properties.enthalpy_J,0,0,"no-gas enthalpy");
  near(r.properties.entropy_J_per_K,10*gas_constant,1e-12,"no-gas entropy");
  near(r.properties.gibbs_energy_J,-10000*gas_constant,1e-8,"no-gas Gibbs");
  near(r.properties.ideal_gas_volume_m3,0,0,"no-gas volume");
  near(r.element_residuals_mol[0],0,1e-12,"no-gas balance");
  std::reverse(req.candidates.begin(),req.candidates.end());
  const auto reverse=solve(req,species);
  check(amount(reverse,"Xs")==2 && amount(reverse,"Xg")==0,"no-gas order dependence");
  Request only=req;only.candidates={"Xs"};check(amount(solve(only,species),"Xs")==2,"pure-only request");
  auto unsupported=only;unsupported.pressure_Pa=0;unsupported.volume_m3=1;
  rejects([&]{(void)solve(unsupported,species);},"no-gas TV accepted without condensed volume");
  unsupported=only;unsupported.ionized=true;
  rejects([&]{(void)solve(unsupported,species);},"no-gas ionized request accepted");
  unsupported=only;unsupported.fixed_species={{"Xs",.1}};
  rejects([&]{(void)solve(unsupported,species);},"no-gas FIX without free phase accepted");
  rejects([&]{(void)solve_with_iteration_limit(req,species,0);},"zero iteration limit ignored in no-gas case");
  auto tie=species;tie[3].synthetic_g_rt=-10;
  rejects([&]{(void)solve(req,tie);},"equal condensed minima accepted");
  tie[3].synthetic_g_rt=-10+5e-11;
  rejects([&]{(void)solve(req,tie);},"near-equal condensed minima accepted");
  auto boundary=species;boundary[2].synthetic_g_rt=0;
  Request one_gas=req;one_gas.candidates={"Xg","Xs"};
  rejects([&]{(void)solve(one_gas,boundary);},"gas phase boundary accepted");
  boundary[2].synthetic_g_rt=-5e-11;
  rejects([&]{(void)solve(one_gas,boundary);},"near gas phase boundary accepted");
  // Neither gas weight alone exceeds 1, but their sum does: no-gas is unstable.
  boundary[2].synthetic_g_rt=-.4;boundary[3].synthetic_g_rt=20;
  auto gas_result=solve(req,boundary);
  check(amount(gas_result,"Xg")>0 && amount(gas_result,"X2g")>0,"gas logsum stability ignored");
  Request sodium{600,100000,{}, {"Na","Na2","Na(L)"}};
  const auto na=*element_index("Na");sodium.element_moles[na]=1;
  const auto actual=solve(sodium,data);const auto p=nasa_properties(find_species(data,"Na(L)"),600);
  check(amount(actual,"Na(L)")==1 && amount(actual,"Na")==0 && amount(actual,"Na2")==0,"Na liquid equilibrium");
  near(actual.properties.enthalpy_J,p.h_J_mol,1e-8,"Na liquid enthalpy");
  near(actual.properties.entropy_J_per_K,p.s_J_mol_K,1e-10,"Na liquid entropy");
  near(actual.properties.gibbs_energy_J,p.g_rt*gas_constant*600,1e-7,"Na liquid Gibbs");
  near(actual.properties.ideal_gas_volume_m3,0,0,"Na liquid gas volume");
  const auto serialized=parse(json(actual));
  check(serialized.object.at("properties").object.at("ideal_gas_volume_m3").number==0,"no-gas JSON volume");
  ParsedCommand command{};command.tp=sodium;
  const auto output=execute_single(command,data);
  check(output.snapshot && std::find(output.snapshot->warnings.begin(),output.snapshot->warnings.end(),condensed_volume_warning)!=output.snapshot->warnings.end(),"no-gas user warning missing");
  check(parse(output.text).object.at("volume_warning").text==condensed_volume_warning,"no-gas JSON warning missing");
  check(command_report(output).find(condensed_volume_warning)!=std::string::npos,"no-gas advanced report warning missing");
}
static void normalized_condensate_tests() {
  const std::vector<Species> data{
    {"X",{1},false,{},true,5,"synthetic"},
    {"Y",{0,1},false,{},true,5,"synthetic"},
    {"X(s)",{1},true,{},true,0,"synthetic"},
    {"Y(s)",{0,1},true,{},true,0,"synthetic"},
    {"X2Y3(s)",{2,3},true,{},true,-10,"synthetic"}};
  Request req{2000,standard_pressure,{},{"X","Y","X(s)","Y(s)","X2Y3(s)"}};
  const auto condensed=[&](double x,double y,double extra_x,double extra_y) {
    req.element_moles={x,y};
    for(int order=0;order<2;++order) {
      const auto r=solve(req,data);
      check(amount(r,"X")==0 && amount(r,"Y")==0,"spurious gas above X2Y3");
      near(amount(r,"X2Y3(s)"),std::min(x/2,y/3),2e-15,"normalized X2Y3 solid");
      near(amount(r,"X(s)"),extra_x,1e-8*extra_x,"normalized X solid excess");
      near(amount(r,"Y(s)"),extra_y,1e-8*extra_y,"normalized Y solid excess");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
  };
  // DOS mass normalization for Ga2O3 and Cr2O3 rounds X/2 one ULP
  // above and below Y/3 respectively, despite the exact 2:3 feed.
  for(double mass:{187.4442,151.9904}) {
    const double x=(2/mass)*1000,y=(3/mass)*1000;
    check(x/2==std::nextafter(y/3,mass==187.4442?x:0.),"expected one ULP in normalized feed");
    condensed(x,y,0,0);
  }
  // Use the actual representable excess after rounding the input.
  const double rich_x=2+1e-13,rich_y=3+1e-13;
  condensed(rich_x,3,rich_x-2,0);
  condensed(2,rich_y,0,rich_y-3);
}
static void shared_element_saturation_tests() {
  // At P0, yX*yY = yX*yZ = exp(-10) above the two saturated salts.
  // One ulp of X selects either a third solid or a finite vapor.
  const std::vector<Species> data{
    {"X",{1},false,{},true,0,"synthetic"}, {"Y",{0,1},false,{},true,0,"synthetic"},
    {"Z",{0,0,1},false,{},true,0,"synthetic"}, {"X(s)",{1},true,{},true,-2,"synthetic"},
    {"XY(s)",{1,1},true,{},true,-10,"synthetic"}, {"XZ(s)",{1,0,1},true,{},true,-10,"synthetic"}};
  for(double x:{std::nextafter(2.,0.),2.,std::nextafter(2.,3.)}) {
    Request req{1000,standard_pressure,{x,1,1},{"X","Y","Z","X(s)","XY(s)","XZ(s)"},false};
    for(int order=0;order<2;++order) {
      const auto r=solve(req,data);
      const double gas=amount(r,"X")+amount(r,"Y")+amount(r,"Z");
      if(x<2)near(gas*std::sqrt(1-8*std::exp(-10.))/(2-x),1,1e-8,"shared salt vapor");
      else check(gas==0,"unexpected shared salt vapor");
      check(amount(r,"X(s)")==std::max(0.,x-2),"shared salt excess");
      std::reverse(req.candidates.begin(),req.candidates.end());
    }
  }
}

static void binary_no_gas_tp_tests() {
  // The only balanced mixture is XYZ. The two inactive phases impose
  // nearly opposing inequalities on the two free element potentials.
  const std::vector<Species> ternary{
    {"XYZ(s)",{1,1,1},true,{},true,0,"synthetic"},
    {"X(s)",{1,0,0},true,{},true,-1,"synthetic"},
    {"Y2Z3(s)",{0,2,3},true,{},true,0,"synthetic"}};
  Request ternary_req{1000,standard_pressure,{1,1,1},{"XYZ(s)","X(s)","Y2Z3(s)"}};
  near(amount(solve(ternary_req,ternary),"XYZ(s)"),1,1e-12,"stoichiometric ternary condensate");
  // A small resolvable excess cannot disappear into the stoichiometric phase.
  const std::vector<Species> excess{
    {"X",{1,0},false,{},true,0,"synthetic"},
    {"Y",{0,1},false,{},true,0,"synthetic"},
    {"XY(s)",{1,1},true,{},true,-10,"synthetic"}};
  Request unbalanced{1000,standard_pressure,{1+1e-11,1},{"X","Y","XY(s)"}};
  const auto trace=solve(unbalanced,excess);
  near((amount(trace,"X")-amount(trace,"Y"))/(unbalanced.element_moles[0]-1),1,1e-8,"lost gaseous excess");
  for(bool ionized:{false,true}) {
    std::vector<Species> data{
      {"X",{1,0},false,{},true,0,"synthetic"},
      {"Y",{0,1},false,{},true,0,"synthetic"},
      {"X(s)",{1,0},true,{},true,-2,"synthetic"},
      {"Y(s)",{0,1},true,{},true,-3,"synthetic"},
      {"XY(s)",{1,1},true,{},true,-4,"synthetic"}};
    if(ionized) {
      // The electron weight alone exceeds P/P0. At charge neutrality
      // the two charged weights sum to 2 sqrt(exp(lambda_X)/5).
      data.push_back({"X+",{1,0},false,{},true,std::log(10.),"synthetic",1});
      data.push_back({"e-",{},false,{},true,-std::log(2.),"synthetic",-1});
    }
    Request req{1000,standard_pressure,{2,1},{},ionized};
    for(const auto& s:data)req.candidates.push_back(s.name);
    const auto condensed=[&](double x,double y,double xy,double g_rt) {
      const auto r=solve(req,data);
      check(r.ionized==ionized && r.amounts.size()==data.size() && !r.ideal_solution_model,
            "binary condensate model");
      for(const auto& a:r.amounts)if(!a.condensed)near(a.moles,0,0,"binary condensate gas");
      near(amount(r,"X(s)"),x,1e-10,"binary X solid");
      near(amount(r,"Y(s)"),y,1e-10,"binary Y solid");
      near(amount(r,"XY(s)"),xy,1e-10,"binary XY solid");
      near(r.properties.ideal_gas_volume_m3,0,0,"binary condensate gas volume");
      near(r.properties.gibbs_energy_J/(gas_constant*req.temperature_K),g_rt,1e-10,"binary Gibbs");
      near(r.properties.entropy_J_per_K/gas_constant,-g_rt,1e-10,"pure solids acquired mixing entropy");
      check(r.input_element_moles==req.element_moles && r.charge_residual_mol==0 &&
            r.max_kkt_residual<=1e-8,"binary condensate verification");
      for(double residual:r.element_residuals_mol)near(residual,0,1e-10,"binary condensate balance");
    };
    // XY competes with one mole each of X and Y, whose combined g/RT is -5.
    condensed(2,1,0,-7);
    data[4].synthetic_g_rt=-5;
    rejects([&]{(void)solve(req,data);},"equal binary condensed minima accepted");
    data[4].synthetic_g_rt=-6;
    condensed(1,0,1,-8);
    std::reverse(req.candidates.begin(),req.candidates.end());
    condensed(1,0,1,-8);
    req.element_moles={1,1};
    condensed(0,0,1,-6);
    std::reverse(req.candidates.begin(),req.candidates.end());
    condensed(0,0,1,-6);

    // Each saturated vapor is below P. Their sum exceeds P in the neutral
    // case, while the ionized case needs the charged pair to cross P.
    data[2].synthetic_g_rt=data[3].synthetic_g_rt=std::log(ionized?.45:.6);
    data[4].synthetic_g_rt=0;
    const auto gas=solve(req,data);
    for(const auto& a:gas.amounts)if(a.condensed)near(a.moles,0,1e-10,"unstable binary solid");
    near(amount(gas,"X"),ionized?.5:1.,1e-9,"binary vapor X");
    near(amount(gas,"Y"),1,1e-9,"binary vapor Y");
    if(ionized) {
      // X+ and e- fractions are both 1/5, X is 1/5 and Y is 2/5.
      near(amount(gas,"X+"),.5,1e-9,"binary vapor ion");
      near(amount(gas,"e-"),.5,1e-9,"binary vapor electron");
      near(gas.charge_residual_mol,0,1e-9,"binary vapor charge");
    }
  }
}
static void ionized_no_gas_tp_tests(const std::vector<Species>& data) {
  // At lambda=-ln(2), S0=1/2, S+=1/16+1/16 and S-=1/4+1/4.
  // The electroneutral gas threshold is 1, whereas the unbalanced sum is 9/8.
  const double l=std::log(2.);
  std::vector<Species> species{
    {"X-",{1},false,{},true,l,"synthetic",-1},
    {"e-",{},false,{},true,2*l,"synthetic",-1},
    {"X2+",{2},false,{},true,2*l,"synthetic",1},
    {"X",{1},false,{},true,0,"synthetic"},
    {"X+",{1},false,{},true,3*l,"synthetic",1},
    {"Xs",{1},true,{},true,-l,"synthetic"}};
  Request req{1000,1.05*standard_pressure,{2},{"X-","Xs","e-","X2+","X","X+"},true};
  const auto solid=solve(req,species);
  check(solid.ionized && solid.amounts.size()==species.size(),"ionized condensate metadata");
  for(size_t i=0;i<species.size();++i) {
    const auto& a=solid.amounts[i];
    check(a.name==species[i].name && a.charge==species[i].charge && a.condensed==species[i].condensed,
          "ionized condensate species order or charge");
    near(a.moles,a.condensed?2.:0.,0,"ionized condensate amounts");
  }
  check(solid.input_element_moles==req.element_moles && solid.element_residuals_mol[0]==0 &&
        solid.charge_residual_mol==0 && solid.properties.ideal_gas_volume_m3==0,"ionized condensate balance");
  std::reverse(req.candidates.begin(),req.candidates.end());
  check(amount(solve(req,species),"Xs")==2,"ionized condensate order dependence");
  rejects([&]{auto q=req;q.candidates={"Xs","X","X+","X-"};solve(q,species);},"condensate without electron accepted");
  rejects([&]{auto q=req;q.candidates={"Xs","X","X-","e-"};solve(q,species);},"condensate without cation accepted");
  req.pressure_Pa=standard_pressure;
  bool boundary=false;
  try { (void)solve(req,species); }
  catch(const TPNumericalError& e) { boundary=std::string(e.what()).find("indeterminate")!=std::string::npos; }
  check(boundary,"ionized gas phase boundary not reported");
  req.pressure_Pa=.95*standard_pressure;
  const auto gas=solve(req,species);
  check(amount(gas,"Xs")==0 && amount(gas,"e-")>0 && gas.properties.ideal_gas_volume_m3>0,"unstable ionized condensate retained");
  near(gas.charge_residual_mol,0,1e-9,"ionized vapor charge");
  near(gas.element_residuals_mol[0],0,1e-9,"ionized vapor balance");
  // If the only vapor is X+ and e-, charge balance fixes both partial
  // pressures at P/2. With zero standard potentials the transition is 2 P0.
  {
    std::vector<Species> ions{
      {"X+",{1},false,{},true,0,"synthetic",1},
      {"e-",{},false,{},true,0,"synthetic",-1},
      {"Xs",{1},true,{},true,0,"synthetic"}};
    Request q{1000,1.9*standard_pressure,{2},{"X+","e-","Xs"},true};
    for(int order=0;order<2;++order) {
      q.pressure_Pa=1.9*standard_pressure;
      const auto vapor=solve(q,ions);
      near(amount(vapor,"X+"),2,1e-10,"pure ionic vapor amount");
      near(amount(vapor,"e-"),2,1e-10,"pure ionic vapor electron amount");
      near(amount(vapor,"Xs"),0,0,"pure ionic vapor retained unstable condensate");
      check(vapor.max_kkt_residual<=1e-8 && std::abs(vapor.charge_residual_mol)<1e-10,
            "pure ionic vapor equilibrium");
      q.pressure_Pa=2*standard_pressure;
      rejects([&]{(void)solve(q,ions);},"pure ionic vapor boundary accepted");
      q.pressure_Pa=2.1*standard_pressure;
      near(amount(solve(q,ions),"Xs"),2,0,"pure ionic vapor displaced stable condensate");
      std::reverse(ions.begin(),ions.end());
      std::reverse(q.candidates.begin(),q.candidates.end());
    }
  }
  // A large electron weight alone cannot sustain an electroneutral vapor.
  species[1].synthetic_g_rt=-800;
  species[2].synthetic_g_rt=species[4].synthetic_g_rt=840;
  check(amount(solve(req,species),"Xs")==2,"electron weight destabilized condensate");
  // A doubly charged vapor has weights 1/4 (X), 1/4 (X+2), 1/2 (e-)
  // at charge potential 5. Treating X+2 as singly charged shifts the boundary.
  std::vector<Species> doubly{
    {"X",{1},false,{},true,2*l,"synthetic"},
    {"X+2",{1},false,{},true,2*l+10,"synthetic",2},
    {"e-",{},false,{},true,l-5,"synthetic",-1},
    {"Xs",{1},true,{},true,0,"synthetic"}};
  req.candidates={"X","X+2","e-","Xs"};
  req.pressure_Pa=1.05*standard_pressure;
  check(amount(solve(req,doubly),"Xs")==2,"doubly charged vapor over a stable condensate");
  req.pressure_Pa=standard_pressure;
  rejects([&]{(void)solve(req,doubly);},"doubly charged gas boundary accepted");
  req.pressure_Pa=.95*standard_pressure;
  const auto plasma=solve(req,doubly);
  check(amount(plasma,"Xs")==0 && amount(plasma,"X+2")>0,"doubly charged gas suppressed");
  near(amount(plasma,"e-"),2*amount(plasma,"X+2"),1e-9,"doubly charged vapor balance");
  const auto graphite=solve(Request{2000,standard_pressure,{1},{"C","C+","C-","e-","C(gr)"},true},data);
  check(graphite.ionized && amount(graphite,"C(gr)")==1 && graphite.properties.ideal_gas_volume_m3==0,
        "NASA ionized graphite equilibrium");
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
  no_gas_tp_tests(d);
  ionized_no_gas_tp_tests(d);
  normalized_condensate_tests();
  binary_no_gas_tp_tests();
  shared_element_saturation_tests();
  condensed_trace_tests();
  forced_zero_tests();
  paired_condensed_trace_tests();
  fixed_condensate_vapor_tests();
  fixed_compound_vapor_tests();
  required_condensate_tests();
  fixed_atomic_ion_tests();
  binary_condensed_tv_tests();
  ternary_saturation_tests();
  paired_metal_condensate_tests();
  inactive_binary_condensate_tests();
  stoichiometric_trace_condensate_tests();
  trace_solid_in_molecular_vapor_tests();
  neutral_cluster_seed_tests();
  multiple_solid_balance_tests();
  budget_tests(d);
  // ASTRA EXAMPLE1 neutral approximation: 20% CO2 / 80% O2 at 0.01 MPa.
  // Full eligible NASA set includes carbon clusters and graphite; graphite is
  // unstable at 4000 K and the forced-active solve must not stall there.
  ElementVector example_atoms{};
  example_atoms[0]=200.0/(12.0107+2*15.9994);
  example_atoms[2]=2*example_atoms[0]+2*800.0/(2*15.9994);
  for(double t:{3000.0,3500.0,4000.0}) {
    auto names=automatic_candidates(example_atoms,t,t,false,d);
    Request q{t,10000,example_atoms,names}; auto result=solve(q,d);
    check(result.max_kkt_residual<=1e-8,"DOS example KKT");
    for(size_t e=0;e<element_count;++e) check(std::abs(result.element_residuals_mol[e])<=1e-7,"DOS example balance");
    if(t==4000.0) near(amount(result,"C(gr)"),0,1e-12,"DOS example graphite must be inactive");
    if(t==4000.0) rejects([&]{solve_with_iteration_limit(q,d,1);},"DOS example short iteration cap ignored");
  }
  const auto auto_tp=parse_command({"--temperature","2500","--pressure-pa","100000","--element","H=4","--element","O=2"},d);
  check(std::find(auto_tp.tp.candidates.begin(),auto_tp.tp.candidates.end(),"H2O")!=auto_tp.tp.candidates.end(),"automatic TP missing water");
  check(std::find(auto_tp.tp.candidates.begin(),auto_tp.tp.candidates.end(),"CO2")==auto_tp.tp.candidates.end(),"automatic TP included absent element");
  check(execute_command({"--temperature","2500","--pressure-pa","100000","--species","H2=2","--species","O2=1"},d).exit_code==0,"automatic TP calculation");
  const auto auto_hp=parse_command({"--pressure-pa","101325","--enthalpy-j","0","--t-min","2500","--t-max","3500","--species","H2=2","--species","O2=1"},d);
  check(!auto_hp.hp_request.candidates.empty(),"automatic HP missing candidates");
  for(const auto& name:auto_hp.hp_request.candidates) check(!find_species(d,name).condensed,"automatic HP included condensed phase");
  const auto explicit_tp=parse_command({"--temperature","2500","--pressure-pa","100000","--species","H2=1","--candidates","H2"},d);
  check(explicit_tp.tp.candidates==std::vector<std::string>{"H2"},"explicit candidates replaced");
  rejects([&]{parse_command({"--temperature","1","--pressure-pa","100000","--species","H2=1"},d);},"automatic candidates outside range accepted");
  check(execute_command({"--series-axis","tp-temperature","--series-start","2500","--series-end","2600","--series-count","2","--pressure-pa","100000","--species","H2=1"},d).exit_code==0,"automatic series failed");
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
  {
  // H <=> H2 with g0/RT=0 and 1 mol fixed Ar at p=p0.
  // Analytic solution: a=(sqrt(41)-1)/10, n(H)=2a, n(H2)=1-a.
  const auto& argon=find_species(d,"Ar");
  Request fixed_gas{1000,100000,{0,2,0,0},{"H","H2","Ar"}};
  fixed_gas.element_moles[*element_index("Ar")]=1;
  fixed_gas.fixed_species={{"Ar",1}};
  const std::vector<Species> fixed_data{a,a2,argon};
  const auto fixed_result=solve(fixed_gas,fixed_data);
  const double fa=(std::sqrt(41.0)-1)/10, h=2*fa, h2=1-fa, ng=1+h+h2;
  near(amount(fixed_result,"H"),h,1e-10,"fixed gas analytic H");
  near(amount(fixed_result,"H2"),h2,1e-10,"fixed gas analytic H2");
  near(amount(fixed_result,"Ar"),1,0,"fixed gas amount");
  near(h*h/(h2*ng),1,1e-12,"fixed gas law of mass action");
  near(fixed_result.element_residuals_mol[*element_index("Ar")],0,1e-10,"fixed-only element balance");
  check(fixed_result.max_kkt_residual<1e-8,"fixed gas KKT");
  const auto ar_prop=nasa_properties(argon,1000);
  const double expected_s=ar_prop.s_J_mol_K-gas_constant*(std::log(1/ng)+h*std::log(h/ng)+h2*std::log(h2/ng));
  near(fixed_result.properties.enthalpy_J,ar_prop.h_J_mol,1e-7,"fixed gas enthalpy");
  near(fixed_result.properties.entropy_J_per_K,expected_s,1e-8,"fixed gas entropy with dilution");
  near(fixed_result.properties.frozen_heat_capacity_J_per_K,ar_prop.cp_J_mol_K,1e-10,"fixed gas Cp");
  near(fixed_result.properties.gibbs_energy_J,ar_prop.h_J_mol-1000*expected_s,1e-5,"fixed gas Gibbs energy");
  near(fixed_result.properties.ideal_gas_volume_m3,ng*gas_constant*1000/100000,1e-12,"fixed gas volume");
  // The fixed gas may share elements with free reactive gases. Its prescribed
  // chemical potential must not be used as a stationarity condition.
  Species h3{"H3",{0,3,0,0},false,{},true,-100,"synthetic"};
  Request shared{1000,100000,{0,3,0,0},{"H","H2","H3"}};
  shared.fixed_species={{"H3",1.0/3}};
  const auto shared_result=solve(shared,{a,a2,h3});
  const double shared_h=amount(shared_result,"H"),shared_h2=amount(shared_result,"H2"),shared_ng=shared_h+shared_h2+1.0/3;
  near(shared_h+2*shared_h2,2,1e-10,"fixed shared element remainder");
  near(shared_h*shared_h/(shared_h2*shared_ng),1,1e-10,"fixed shared gas mass action");
  near(amount(shared_result,"H3"),1.0/3,0,"fixed shared gas amount");
  check(shared_result.max_kkt_residual<1e-8,"fixed shared gas KKT");
  // The fixed phase is not required to satisfy the free-phase stability KKT.
  const auto& graphite=find_species(d,"C(gr)");
  Request fixed_solid{1000,100000,{1,2,0,0},{"H","H2","C(gr)"}};
  fixed_solid.fixed_species={{"C(gr)",1}};
  const auto solid_result=solve(fixed_solid,{a,a2,graphite});
  const auto solid_prop=nasa_properties(graphite,1000);
  const double sh=2/std::sqrt(5.0), sh2=(2-sh)/2, sn=sh+sh2;
  near(amount(solid_result,"C(gr)"),1,0,"fixed solid amount");
  near(amount(solid_result,"H"),sh,1e-10,"fixed solid free gas amount");
  near(solid_result.properties.enthalpy_J,solid_prop.h_J_mol,1e-7,"fixed solid enthalpy");
  near(solid_result.properties.frozen_heat_capacity_J_per_K,solid_prop.cp_J_mol_K,1e-10,"fixed solid Cp");
  const double solid_s=solid_prop.s_J_mol_K-gas_constant*(sh*std::log(sh/sn)+sh2*std::log(sh2/sn));
  near(solid_result.properties.entropy_J_per_K,solid_s,1e-8,"fixed solid entropy");
  near(solid_result.properties.gibbs_energy_J,solid_prop.h_J_mol-1000*solid_s,1e-5,"fixed solid Gibbs energy");
  check(solid_result.max_kkt_residual<1e-8,"fixed solid must not enter free-phase KKT");
  auto tv_solid=fixed_solid;
  tv_solid.pressure_Pa=0;
  tv_solid.volume_m3=sn*gas_constant*1000/standard_pressure;
  rejects([&]{solve(tv_solid,{a,a2,graphite});},"default TV allowed a fixed condensate");
  tv_solid.allow_fixed_condensate_volume=true;
  const auto solid_tv=solve(tv_solid,{a,a2,graphite});
  check(solid_tv.gas_only_condensed_volume_ignored && solid_tv.max_kkt_residual<1e-8,
        "fixed solid TV volume model or KKT");
  near(solid_tv.pressure_Pa,standard_pressure,1e-4,"fixed solid changed gas pressure");
  near(amount(solid_tv,"C(gr)"),1,0,"TV fixed condensate amount");
  near(amount(solid_tv,"H"),sh,1e-9,"TV fixed solid free gas amount");
  near(solid_tv.properties.enthalpy_J,solid_prop.h_J_mol,1e-7,"TV fixed solid enthalpy");
  near(solid_tv.properties.entropy_J_per_K,solid_s,1e-7,"TV fixed solid entropy");
  tv_solid.candidates.clear();
  tv_solid.element_moles[1]=0;
  rejects([&]{solve(tv_solid,{graphite});},"TV fixed solids alone defined gas pressure");
  Species cgas{"C",{1,0,0,0},false,{},true,0,"synthetic"};
  Species c2gas{"C2",{2,0,0,0},false,{},true,0,"synthetic"};
  Species forced_solid{"C(s)",{1,0,0,0},true,{},true,-100,"synthetic"};
  Request constrained_solid{1000,100000,{2.1,0,0,0},{"C","C2","C(s)"}};
  constrained_solid.fixed_species={{"C(s)",.1}};
  const auto cs=solve(constrained_solid,{cgas,c2gas,forced_solid});
  near(amount(cs,"C(s)"),.1,0,"fixed unstable solid amount");
  near(amount(cs,"C"),2/std::sqrt(5.0),1e-10,"fixed solid sharing free element");
  check(cs.max_kkt_residual<1e-8,"fixed solid is excluded from free-phase KKT");
  auto absent_fixed=fixed_gas;absent_fixed.candidates={"H","H2"};
  near(amount(solve(absent_fixed,fixed_data),"Ar"),1,0,"fixed species outside candidate list");
  auto forbidden=fixed_gas;forbidden.fixed_species={{"Ar",0}};
  rejects([&]{(void)solve(forbidden,fixed_data);},"zero fixed amount with unsatisfied Ar balance accepted");
  Request no_h2{1000,100000,{0,2,0,0},{"H","H2"}};no_h2.fixed_species={{"H2",0}};
  const auto no_h2_result=solve(no_h2,{a,a2});
  near(amount(no_h2_result,"H2"),0,0,"zero FIX suppresses species");
  near(amount(no_h2_result,"H"),2,1e-10,"zero FIX conserves elements");
  auto invalid_fix=fixed_gas;invalid_fix.fixed_species={{"Ar",2}};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"fixed amount exceeding element inventory accepted");
  invalid_fix=fixed_gas;invalid_fix.fixed_species={{"Ar",1},{"Ar",0}};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"duplicate fixed species accepted");
  invalid_fix=fixed_gas;invalid_fix.fixed_species={{"Ar",-1}};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"negative fixed amount accepted");
  invalid_fix=fixed_gas;invalid_fix.fixed_species={{"Ar",std::numeric_limits<double>::quiet_NaN()}};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"NaN fixed amount accepted");
  invalid_fix=fixed_gas;invalid_fix.fixed_species={{"unknown",1}};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"unknown fixed species accepted");
  invalid_fix=fixed_gas;invalid_fix.candidates={"H","H2","Ar","Ar"};
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"duplicate fixed candidate accepted");
  invalid_fix=fixed_gas;invalid_fix.ionized=true;
  rejects([&]{(void)solve(invalid_fix,fixed_data);},"ionized FIX without charge carriers accepted");
  invalid_fix=fixed_gas;invalid_fix.pressure_Pa=0;invalid_fix.volume_m3=.1;
  const auto fixed_tv=solve(invalid_fix,fixed_data);
  near(amount(fixed_tv,"Ar"),1,0,"TV FIX Ar amount");
  near(fixed_tv.properties.ideal_gas_volume_m3,.1,1e-10,"TV FIX gas volume");
  invalid_fix=fixed_gas;invalid_fix.fixed_species={{"H2",1},{"Ar",1}};
  invalid_fix.candidates.clear();
  const auto specified=solve(invalid_fix,fixed_data);
  check(specified.amounts.size()==2 && specified.iterations==0,"fully specified gas should require no iteration");
  near(amount(specified,"H2"),1,0,"fully specified gas H2");
  near(amount(specified,"Ar"),1,0,"fully specified gas Ar");
  near(specified.properties.ideal_gas_volume_m3,2*gas_constant*invalid_fix.temperature_K/invalid_fix.pressure_Pa,1e-10,"specified volume");
  auto solid_only=invalid_fix;
  solid_only.element_moles={1,0,0,0};solid_only.fixed_species={{"C(gr)",1}};
  rejects([&]{(void)solve(solid_only,{graphite});},"fully specified solid without gas");
  Request no_free_gas{1000,100000,{1,2,0,0},{"H2","C(gr)"}};
  no_free_gas.fixed_species={{"H2",1}};
  const auto with_graphite=solve(no_free_gas,{a2,graphite});
  near(amount(with_graphite,"H2"),1,0,"fixed gas above free graphite");
  near(amount(with_graphite,"C(gr)"),1,0,"free graphite with fixed gas");
  near(with_graphite.properties.ideal_gas_volume_m3,gas_constant*.01,1e-12,"fixed gas TP volume");
  near(with_graphite.properties.enthalpy_J,solid_prop.h_J_mol,1e-7,"free graphite enthalpy");
  near(with_graphite.properties.entropy_J_per_K,solid_prop.s_J_mol_K,1e-8,"free graphite entropy");
  near(with_graphite.properties.frozen_heat_capacity_J_per_K,solid_prop.cp_J_mol_K,1e-10,"free graphite Cp");

  // Two independent active solids. Gas entropy uses only the fixed gas mixture.
  Species cs0{"C(s)",{1},true,{},true,0,"synthetic"};
  Species os0{"O(s)",{0,0,1},true,{},true,0,"synthetic"};
  Species cos0{"CO(s)",{1,0,1},true,{},true,-2,"synthetic"};
  Request compounds{1000,0,{2,2,1},{"O(s)","C(s)","CO(s)"},false,.1};
  compounds.element_moles[*element_index("Ar")]=1;
  compounds.fixed_species={{"H2",1},{"Ar",1}};
  const std::vector<Species> phases{a2,argon,cs0,os0,cos0};
  const auto condensed=solve(compounds,phases);
  check(condensed.iterations>0 && condensed.max_kkt_residual<=1e-10,"condensed phase certificate");
  near(amount(condensed,"O(s)"),0,0,"unstable oxide component");
  near(amount(condensed,"C(s)"),1,1e-12,"excess solid carbon");
  near(amount(condensed,"CO(s)"),1,1e-12,"stable oxide");
  near(condensed.pressure_Pa,2*gas_constant*1000/.1,1e-8,"fixed gas TV pressure");
  near(condensed.properties.ideal_gas_volume_m3,.1,1e-12,"fixed gas TV volume");
  const double mixed_s=ar_prop.s_J_mol_K+2*gas_constant*(1-std::log(condensed.pressure_Pa/(2*standard_pressure)));
  near(condensed.properties.entropy_J_per_K,mixed_s,1e-8,"fixed gas mixing and pressure entropy");
  near(condensed.properties.gibbs_energy_J,condensed.properties.enthalpy_J-1000*mixed_s,1e-6,"condensed TV Gibbs energy");
  rejects([&]{solve_with_iteration_limit(compounds,phases,0);},"unverified solid inventory accepted");
  auto missing=compounds;missing.candidates={"C(s)"};
  rejects([&]{solve(missing,phases);},"missing oxygen accepted");
  auto tie=graphite;tie.name="C(tie)";
  auto ambiguous=no_free_gas;ambiguous.candidates.push_back(tie.name);
  rejects([&]{solve(ambiguous,{a2,graphite,tie});},"ambiguous solid selection");
  auto gasless=solid_only;gasless.candidates={"C(gr)"};
  gasless.fixed_species={{"C(s)",.5}};
  rejects([&]{solve(gasless,{cs0,graphite});},"fixed solid wrongly supplied a gas");
  CalculationBudget stop;stop.cancel();compounds.budget=&stop;
  bool cancelled=false;
  try {solve(compounds,phases);}catch(const CalculationCancelled&){cancelled=true;}
  check(cancelled,"fixed gas cancellation lost");

  Species hp{"H+",{0,1},false,{},true,0,"synthetic",1};
  Species e{"e-",{},false,{},true,0,"synthetic",-1};
  Request charged{1000,standard_pressure,{1,2},{"e-","C(gr)"},true};
  charged.fixed_species={{"H+",2}};
  const auto neutralized=solve(charged,{hp,e,graphite});
  near(amount(neutralized,"e-"),2,0,"electron balance above graphite");
  near(neutralized.properties.ideal_gas_volume_m3,4*gas_constant*1000/standard_pressure,1e-12,"electron volume");
  check(neutralized.ionized && neutralized.charge_residual_mol==0,"fixed charge above graphite");
  charged.fixed_species.emplace_back("e-",2);
  near(amount(solve(charged,{hp,e,graphite}),"e-"),2,0,"explicit electrons above graphite");
  charged.fixed_species.back().second=1;
  rejects([&]{solve(charged,{hp,e,graphite});},"unbalanced fixed ions above graphite");
  const Species anion{"O-",{0,0,1},false,{},true,0,"synthetic",-1};
  const Species cation{"N+",{0,0,0,1},false,{},true,0,"synthetic",1};
  charged.element_moles={1,.125,.125};
  charged.fixed_species={{"H+",.125},{"O-",.125}};
  const auto exact=solve(charged,{hp,anion,e,graphite});
  check(exact.ionized && amount(exact,"e-")==0 && amount(exact,"C(gr)")==1,
        "zero electron lost above a stable solid");
  for(double carbon:{0.,1.}) {
    charged.element_moles={carbon,.1,.3,.2};
    charged.fixed_species={{"H+",.1},{"N+",.2},{"O-",.3}};
    const auto trace=solve(charged,{hp,anion,cation,e,graphite});
    check(amount(trace,"e-")==std::ldexp(1.,-55) && trace.charge_residual_mol==0,
          "trace electron lost when gas amount rounds to the fixed total");
  }
  }
  // X(s) fixes the element potential at zero. Each free gas has p/p0=exp(-40)
  // by stationarity (and equal amounts of X+ and e- by charge balance).
  for(bool ion:{false,true}) {
    const std::vector<Species> vapor{
      {"X",{1},false,{},true,0,"synthetic"}, {"X(s)",{1},true,{},true,0,"synthetic"},
      {"X2",{2},false,{},true,40,"synthetic"}, {"X+",{1},false,{},true,40,"synthetic",1},
      {"e-",{},false,{},true,40,"synthetic",-1}, {"Xstar",{1},false,{},true,1000,"synthetic"}};
    Request req{1000,standard_pressure,{2},{"X(s)"},ion};
    req.fixed_species={{"X",1}};
    if(ion)req.candidates.insert(req.candidates.end(),{"X+","e-"});
    else req.candidates.push_back("X2");
    rejects([&]{solve(req,vapor);},"strict mode accepted a rounded gas total");
    req.allow_negligible_traces=true;
    const double q=std::exp(-40.),v=gas_constant*1000/standard_pressure;
    for(bool tv:{false,true}) {
      if(tv){req.pressure_Pa=0;req.volume_m3=v;}
      const auto r=solve(req,vapor);
      const double expected=tv?q:q/(1-(ion?2:1)*q);
      near(amount(r,"X"),1,0,"rounded total changed fixed gas");
      near(amount(r,ion?"X+":"X2")/expected,1,1e-8,"rounded total lost saturated vapor");
      if(ion)near(amount(r,"e-")/expected,1,1e-8,"rounded total lost electrons");
      near(amount(r,"X(s)"),1,1e-9,"rounded total solid inventory");
      near(r.pressure_Pa/standard_pressure,1,1e-9,"rounded total pressure");
      near(r.properties.ideal_gas_volume_m3/v,1,1e-9,"rounded total gas volume");
      check(r.max_kkt_residual<=1e-8 && std::abs(r.charge_residual_mol)<=1e-9*expected &&
            std::none_of(r.amounts.begin(),r.amounts.end(),[](const auto& a){return a.trace;}),
            "rounded total stationarity, charge or trace marker");
    }
    req.candidates.push_back("Xstar");
    rejects([&]{solve(req,vapor);},"rounded total hid gas underflow");
  }
  // AB carries almost the entire free inventory. Each molecule of B2
  // requires two A atoms in the only phase that can take them up.
  for(bool fix:{false,true})for(bool tv:{false,true}) {
    const std::vector<Species> vapor{
      {"AB",{1,1},false,{},true,0,"synthetic"}, {"B2",{0,2},false,{},true,50,"synthetic"},
      {"A(c)",{1},true,{},true,0,"synthetic"}, {"AB(c)",{1,1},true,{},true,2,"synthetic"},
      {"A",{1},false,{},true,0,"synthetic"}, {"B",{0,1},false,{},true,0,"synthetic"}};
    const double feed=fix?1.25:1.;
    Request req{1000,standard_pressure,{feed,feed},{"AB(c)","AB","B2","A(c)"},false};
    if(fix)req.fixed_species={{"A",.25},{"B",.25}};
    if(tv){req.pressure_Pa=0;req.volume_m3=gas_constant*1000/standard_pressure;}
    const auto r=solve(req,vapor);
    const double expected=std::exp(-50.)/(fix && !tv ? 1.5 : 1.);
    near(amount(r,"B2")/expected,1,1e-8,"one-sided vapor equilibrium");
    near(amount(r,"A(c)")/(2*expected),1,1e-8,"one-sided trace solid");
    near(amount(r,"AB"),1,1e-10,"one-sided bulk gas");
    check(amount(r,"AB(c)")==0 && r.max_kkt_residual<=1e-8,"one-sided phase stability");
    req.candidates.pop_back();
    rejects([&]{solve(req,vapor);},"one-sided vapor accepted without a balancing phase");
    if(!fix) {
      req.allow_forced_zeros=true;
      const auto restricted=solve(req,vapor);
      check(amount(restricted,"B2")==0 && amount(restricted,"AB(c)")==0,"automatic vapor boundary");
      near(amount(restricted,"AB"),1,1e-10,"automatic vapor balance");
    }
  }
  // Subtraction from a much larger feed can round a real excess to zero.
  // The proposed cancellation must also hold before subtracting FIX.
  {
    const Species a{"A",{1},false,{},true,0,"synthetic"},b{"B2",{0,2},false,{},true,0,"synthetic"};
    Request req{1000,standard_pressure,{20,40},{"AB2"},false};
    detail::PairedPhase row{1,0,{},{},{2,-1}};
    check(detail::reconcile_fixed_feed(row,req,{0,1},{{&a,.01},{&b,.01}}),"exact fixed gas cancellation");
    const double more=std::nextafter(.01,1.);
    check(!detail::reconcile_fixed_feed(row,req,{0,1},{{&a,.01},{&b,more}}),"hidden fixed gas excess");
    check(!detail::reconcile_fixed_feed(row,req,{0,1},{{&b,.01},{&a,more}}),"hidden fixed gas deficit");
  }
  // Independently subtracting FIX would create a spurious -2^-52
  // in A-B-C. A newly constructed balance must target exactly zero.
  {
    const Species a{"A",{1},false,{},true,0,"synthetic"},b{"B",{0,1},false,{},true,0,"synthetic"},
                  c{"C",{0,0,1},false,{},true,0,"synthetic"};
    Request req{1000,standard_pressure,{4,3,1},{"AB","AC"},false};
    const std::vector<std::pair<const Species*,double>> fixed{{&a,.02},{&b,.01},{&c,.01}};
    detail::PairedPhase row{0,-0x1p-52,{},{},{1,-1,-1}};
    check(!detail::reconcile_fixed_feed(row,req,{0,1,2},fixed),"spurious fixed gas excess accepted");
    check(detail::fixed_feed_target(row.direction,req,{0,1,2},fixed)==0,"spurious partial FIX target");
    req.element_moles[0]=std::nextafter(4.,5.);
    check(detail::fixed_feed_target(row.direction,req,{0,1,2},fixed)==0x1p-50,"partial FIX trace lost");
  }
  // A converged primary trial with two solids and one independent gas
  // row can also establish the tiny free vapor after a large shared FIX.
  {
    ElementVector a{},b{},c{};
    a[*element_index("Na")]=b[*element_index("F")]=c[*element_index("Cl")]=1;
    auto cluster=a;
    cluster[*element_index("Na")]=100;
    const std::vector<Species> vapor{
      {"A",a,false,{},true,0,"synthetic"}, {"B",b,false,{},true,0,"synthetic"},
      {"C",c,false,{},true,0,"synthetic"}, {"A(s)",a,true,{},true,0,"synthetic"},
      {"B(s)",b,true,{},true,0,"synthetic"}, {"Astar",cluster,false,{},true,1000,"synthetic"},
      {"Afix",a,false,{},true,0,"synthetic"}};
    Request req{1000,0,{},{"A","B","C","A(s)","B(s)","Astar"},false,gas_constant*1000/standard_pressure};
    req.element_moles[*element_index("Na")]=0x1p55+16;
    req.element_moles[*element_index("F")]=16;
    req.element_moles[*element_index("Cl")]=1;
    req.fixed_species={{"Afix",0x1p55}};
    req.allow_negligible_traces=true;
    const auto r=solve_with_iteration_limit(req,vapor,1000);
    for(const auto* name:{"A","B","C"})near(amount(r,name),1,1e-8,"shared FIX primary gas");
    for(const auto* name:{"A(s)","B(s)"})near(amount(r,name),15,1e-8,"shared FIX primary solid");
    check(std::any_of(r.amounts.begin(),r.amounts.end(),[](const auto& item){
      return item.name=="Astar" && item.trace;
    }),"shared FIX primary trace");
  }
  // With two independent solids, the vapor pressures are known even
  // if adding the free gas leaves the fixed amount unchanged in double.
  for(bool ion:{false,true})for(bool tv:{false,true}) {
    const std::vector<Species> vapor{
      {"A(c)",{1},true,{},true,0,"synthetic"}, {"AB(c)",{1,1},true,{},true,0,"synthetic"},
      {"A",{1},false,{},true,50,"synthetic"}, {"B",{0,1},false,{},true,100,"synthetic"},
      {"B2",{0,2},false,{},true,0,"synthetic"}, {"B3",{0,3},false,{},true,800,"synthetic"},
      {"A+",{1},false,{},true,100,"synthetic",1}, {"e-",{},false,{},true,100,"synthetic",-1},
      {"B2+",{0,2},false,{},true,800,"synthetic",1}};
    Request req{1000,standard_pressure,{1,1},{"A(c)","AB(c)","A","B3","B"},ion};
    req.fixed_species={{"B2",.125}};
    if(ion)req.candidates.insert(req.candidates.end(),{"A+","e-","B2+"});
    if(tv){req.pressure_Pa=0;req.volume_m3=.125*gas_constant*1000/standard_pressure;}
    rejects([&]{solve(req,vapor);},"strict mode lost unrepresentable traces");
    req.allow_negligible_traces=true;
    const auto r=solve(req,vapor);
    near(amount(r,"A(c)"),.25,1e-12,"minor fixed-feed solid");
    near(amount(r,"AB(c)"),.75,1e-12,"major fixed-feed solid");
    near(amount(r,"A")/(.125*std::exp(-50.)),1,1e-8,"fixed-feed A vapor");
    near(amount(r,"B")/(.125*std::exp(-100.)),1,1e-8,"fixed-feed B vapor");
    if(ion)near(amount(r,"A+")/amount(r,"e-"),1,1e-8,"fixed-feed ion balance");
    check(std::count_if(r.amounts.begin(),r.amounts.end(),[](const auto& a){return a.trace;})==(ion?2:1),
          "wrong number of verified traces after FIX");
    req.candidates.erase(req.candidates.begin()+4);
    rejects([&]{solve(req,vapor);},"accepted a trace with no resolved B carrier");
  }
  // A user-defined solid with a fractional formula unit cannot use
  // integer elimination. The full balance still has a unique solution.
  {
    const std::vector<Species> phases{
      {"A",{1,0,0,0},false,{},true,2,"synthetic"},
      {"B",{0,1,0,0},false,{},true,3,"synthetic"},
      {"C",{0,0,1,0},false,{},true,0,"synthetic"},
      {"D",{0,0,0,1},false,{},true,0,"synthetic"},
      {"A(s)",{.5,0,0,0},true,{},true,0,"synthetic"},
      {"B(s)",{0,1,0,0},true,{},true,0,"synthetic"}};
    Request req{1000,0.,{1,1,1,1},{"A","B","C","D","A(s)","B(s)"}};
    req.volume_m3=gas_constant*1000/standard_pressure;
    const auto r=solve(req,phases);
    near(amount(r,"A(s)"),2*(1-std::exp(-2.)),1e-8,"fractional phase balance");
    near(amount(r,"B(s)"),1-std::exp(-3.),1e-8,"independent second phase balance");
  }
  // A fixed gas can be the only carrier of an independent element.
  // Its rounded total must not suppress a resolved vapor or invent a
  // numeric zero for a negligible trace of a different element.
  for(bool tv:{false,true})for(double g:{707.5,1000.}) {
    if(g==707.5 && !tv)continue;
    const std::vector<Species> vapor{
      {"A",{1,0},false,{},true,40,"synthetic"},
      {"A(s)",{1,0},true,{},true,0,"synthetic"},
      {"Astar",{1,0},false,{},true,g,"synthetic"},
      {"B",{0,1},false,{},true,0,"synthetic"}};
    // At fixed V with g=707.5 the amount is still normal but its
    // fraction in the total mixture is below the normal range.
    const double carrier=tv ? 10. : 1.;
    Request req{1000,tv?0.:standard_pressure,{1,carrier},{"A","A(s)","Astar"}};
    req.fixed_species={{"B",carrier}};
    if(tv)req.volume_m3=gas_constant*1000/standard_pressure;
    rejects([&]{(void)solve(req,vapor);},"strict mode hid an independent vapor trace");
    req.allow_negligible_traces=true;
    const auto r=solve(req,vapor);
    near(amount(r,"B"),carrier,0,"independent fixed carrier changed");
    near(amount(r,"A")/std::exp(-40.),1,1e-8,"resolved free vapor disappeared");
    near(amount(r,"A(s)"),1,1e-9,"incorrect independent condensate");
    check(r.amounts.size()==4 && r.amounts[1].name=="Astar" && r.amounts[1].trace &&
          !r.amounts[0].trace && r.max_kkt_residual<=1e-8,"missing independent vapor trace certificate");
  }
  // A genuinely unrepresentable *converged* gas fraction must still fail;
  // allowing underflow in trial iterates must never fabricate a final zero.
  Species unavailable_trace{"Hstar",{0,1,0,0},false,{},true,1000,"synthetic"};
  bool final_underflow=false;
  try { (void)solve(Request{1000,100000,{0,1,0,0},{"H","Hstar"}},{a,unavailable_trace}); }
  catch(const std::runtime_error& e) { final_underflow=std::string(e.what()).find("underflow in converged state for Hstar")!=std::string::npos; }
  check(final_underflow,"unrepresentable converged species must be rejected");
  // exp(-744) may round to a positive subnormal, but its log differs from
  // -744 by about 0.25: accepting it would violate gas stationarity.
  Species rounded_trace{"Hnear",{0,1,0,0},false,{},true,744,"synthetic"};
  bool final_subnormal=false;
  try { (void)solve(Request{1000,100000,{0,1,0,0},{"H","Hnear"}},{a,rounded_trace}); }
  catch(const std::runtime_error& e) { final_subnormal=std::string(e.what()).find("underflow in converged state for Hnear")!=std::string::npos; }
  check(final_subnormal,"subnormal converged species must be rejected");
  // DOS can explicitly retain a trace marker. For a single element
  // either the atom or its dimer suffices to bound the omitted amount.
  for(const auto& trace:{unavailable_trace,rounded_trace}) {
    Request req{1000,standard_pressure,{0,1},{"H",trace.name}};
    req.allow_negligible_traces=true;
    const auto marked=solve(req,{a,trace});
    check(marked.amounts.size()==2 && !marked.amounts[0].trace && marked.amounts[1].trace,"unresolved trace was lost");
    check(marked.amounts[0].moles==1 && marked.element_residuals_mol[1]==0 && marked.max_kkt_residual<=1e-8,"trace balance");
    check(json(marked).find("\"amount_mol\":null,\"trace\":true")!=std::string::npos,"trace reported as zero");
    Species dimer{"H2",{0,2},false,{},true,0,"synthetic"};
    req.candidates.front()="H2";
    const auto molecular=solve(req,{dimer,trace});
    near(amount(molecular,"H2"),.5,1e-10,"trace changed the dimer balance");
    check(molecular.amounts[1].trace && molecular.max_kkt_residual<=1e-8,"missing trace above a neutral dimer");
    near(molecular.amounts[1].log_trace_moles,marked.amounts[1].log_trace_moles-std::log(2.),1e-9,
         "trace did not use molecular gas moles");
    req.allow_negligible_traces=false;
    rejects([&]{(void)solve(req,{dimer,trace});},"strict mode accepted a trace above a dimer");
  }
  {
    Species small{"Hsmall",{0,1},false,{},true,650,"synthetic"};
    Request req{1000,standard_pressure,{0,1},{"H","Hsmall"}};
    req.allow_negligible_traces=true;
    const auto numeric=solve(req,{a,small});
    check(!numeric.amounts[1].trace,"representable trace was suppressed");
    near(amount(numeric,"Hsmall")/std::exp(-650.),1,1e-10,"representable small fraction");
  }
  // A pair of independently resolved molecules bounds every projection
  // of a binary gas balance even when neither monatomic gas is resolved.
  for(bool tv:{false,true}) {
    const std::vector<Species> gases{
      {"A",{1,0},false,{},true,800,"synthetic"},
      {"AB",{1,1},false,{},true,744,"synthetic"},
      {"AB2",{1,2},false,{},true,std::log(2.),"synthetic"},
      {"AB3",{1,3},false,{},true,std::log(2.),"synthetic"}};
    Request req{1000,tv?0.:standard_pressure,{1,2.5},{"A","AB","AB2","AB3"}};
    if(tv)req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
    rejects([&]{(void)solve(req,gases);},"strict mode accepted gas traces in a molecular mixture");
    req.allow_negligible_traces=true;
    const auto r=solve(req,gases);
    check(r.amounts.size()==4 && r.amounts[0].trace && r.amounts[1].trace &&
          !r.amounts[2].trace && !r.amounts[3].trace,"unresolved molecular traces");
    near(amount(r,"AB2"),.5,1e-9,"binary molecular carrier AB2");
    near(amount(r,"AB3"),.5,1e-9,"binary molecular carrier AB3");
    near(r.element_residuals_mol[0],0,1e-9,"binary molecular balance A");
    near(r.element_residuals_mol[1],0,1e-9,"binary molecular balance B");
    // A spectator leaves the same two independent carriers. Hold the
    // partial pressures fixed by doubling P or keeping V unchanged.
    auto diluted=gases;
    diluted.push_back({"C",{0,0,1},false,{},true,0,"synthetic"});
    req.candidates.push_back("C");
    req.element_moles[2]=1;
    if(!tv)req.pressure_Pa*=2;
    const auto mix=solve(req,diluted);
    check(mix.amounts[0].trace && mix.amounts[1].trace,"spectator blocked a verified trace");
    near(amount(mix,"AB2"),.5,1e-9,"diluted molecular carrier AB2");
    near(amount(mix,"AB3"),.5,1e-9,"diluted molecular carrier AB3");
    near(amount(mix,"C"),1.,1e-9,"spectator inventory changed");
    check(r.max_kkt_residual<=1e-8 && mix.max_kkt_residual<=1e-8,"binary molecular stationarity");
  }
  // AB and A2B2 cannot bound the A-B projection. Adding independent A2
  // and B2 is still insufficient if their amounts are themselves too small.
  for(bool tv:{false,true}) for(bool weak:{false,true}) {
    const double g=weak?710.:744.;
    std::vector<Species> gases{
      {"AB",{1,1},false,{},true,std::log(2.),"synthetic"},
      {"A2B2",{2,2},false,{},true,std::log(2.),"synthetic"},
      {"A",{1,0},false,{},true,g,"synthetic"},
      {"B",{0,1},false,{},true,g,"synthetic"}};
    Request req{1000,tv?0.:standard_pressure,{1.5,1.5},{"AB","A2B2","A","B"}};
    if(tv)req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
    if(weak) {
      gases.push_back({"A2",{2,0},false,{},true,700,"synthetic"});
      gases.push_back({"B2",{0,2},false,{},true,700,"synthetic"});
      req.candidates.insert(req.candidates.end(),{"A2","B2"});
    }
    req.allow_negligible_traces=true;
    const auto unbounded=[&] {
      try {(void)solve(req,gases);}
      catch(const std::runtime_error& e) {
        if(std::string(e.what()).find("underflow in converged state for A, B")!=std::string::npos)return true;
        throw;
      }
      return false;
    };
    check(unbounded(),"collinear carriers concealed a material trace");
    // Discarding C from a carrier formula would make AB and AC look
    // independent in A,B. Their span cannot resolve A or B alone.
    gases.push_back({"AC",{1,0,1},false,{},true,0,"synthetic"});
    req.candidates.push_back("AC");
    req.element_moles[0]+=1;
    req.element_moles[2]=1;
    if(!tv)req.pressure_Pa*=2;
    check(unbounded(),"third element discarded from trace carrier");
  }
  // A single ulp of metal in excess of X must enter the stable solid,
  // even when a simplex pivot first rounds that amount to zero.
  for(bool reverse:{false,true}) for(bool prefer_a:{false,true}) {
    const double eps=std::numeric_limits<double>::epsilon();
    std::vector<Species> phases{
      {"A",{1},false,{},true,80,"synthetic"},
      {"B",{0,1},false,{},true,80,"synthetic"},
      {"X",{0,0,1},false,{},true,80,"synthetic"},
      {"AX(s)",{1,0,1},true,{},true,prefer_a?-50.:-60.,"synthetic"},
      {"BX(s)",{0,1,1},true,{},true,prefer_a?-60.:-50.,"synthetic"},
      {"A(s)",{1},true,{},true,0,"synthetic"},
      {"B(s)",{0,1},true,{},true,0,"synthetic"}};
    if(reverse)std::reverse(phases.begin(),phases.end());
    Request req{1000,standard_pressure,{1+eps,1,2},{}};
    for(const auto& item:phases)req.candidates.push_back(item.name);
    const auto state=solve(req,phases);
    near(amount(state,"A(s)"),prefer_a?eps:0.,0,"incorrect A(s) excess");
    near(amount(state,"B(s)"),prefer_a?0.:eps,0,"incorrect B(s) excess");
    near(amount(state,"AX(s)"),prefer_a?1.:1.+eps,0,"incorrect AX(s) inventory");
    near(amount(state,"BX(s)"),prefer_a?1.:1.-eps,0,"incorrect BX(s) inventory");
  }
  // AB, A+ and e- span both trace atoms and charge. The bound using A+
  // must be refused when the electron is itself too dilute, even when
  // a second ion keeps the total charge well resolved.
  for(bool tv:{false,true}) for(bool weak:{false,true}) {
    const double g=weak?710.:800.;
    std::vector<Species> gases{
      {"AB",{1,1},false,{},true,0,"synthetic"},
      {"A+",{1},false,{},true,0,"synthetic",1},
      {"e-",{},false,{},true,weak?700.:0.,"synthetic",-1},
      {"A",{1},false,{},true,g,"synthetic"},
      {"B",{0,1},false,{},true,g,"synthetic"}};
    Request req{1000,tv?0.:3*standard_pressure,{weak?3.:2.,1.},{"AB","A+","e-","A","B"},true};
    if(tv)req.volume_m3=gas_constant*req.temperature_K/standard_pressure;
    req.allow_negligible_traces=true;
    if(weak) {
      gases.push_back({"A-",{1},false,{},true,0,"synthetic",-1});
      req.candidates.push_back("A-");
      bool refused=false;
      try {(void)solve(req,gases);}
      catch(const std::runtime_error& e) {
        if(std::string(e.what()).find("underflow in converged state for A, B")==std::string::npos)throw;
        refused=true;
      }
      check(refused,"weak electron incorrectly bounded trace atoms");
    } else {
      auto r=solve(req,gases);
      check(r.amounts[3].trace && r.amounts[4].trace,"unmarked trace bounded by charged carrier");
      near(amount(r,"AB"),1.,1e-9,"binary bound on B");
      near(amount(r,"A+"),1.,1e-9,"ionic bound on A");
      near(amount(r,"e-"),1.,1e-9,"electron in trace bound");
    }
  }
  // Ar <=> Ar+ + e- with one mole of Ar. In the weak ionization limit
  // both charge groups have log(n/mol) = -(g/(RT) + log(P/P0))/2.
  for(bool tv:{false,true}) for(double g:{1300.,2000.,5000.}) {
    const auto argon=*element_index("Ar");
    ElementVector atoms{};atoms[argon]=1;
    const std::vector<Species> gases{
      {"Ar",atoms,false,{},true,0,"synthetic"},
      {"Ar+",atoms,false,{},true,g,"synthetic",1},
      {"e-",{},false,{},true,0,"synthetic",-1}};
    const double pressure=tv?2*standard_pressure:standard_pressure;
    Request req{1000,tv?0.:pressure,atoms,{"Ar","Ar+","e-"},true};
    const double volume=gas_constant*req.temperature_K/pressure;
    if(tv)req.volume_m3=volume;
    if(g>1300)rejects([&]{(void)solve(req,gases);},"strict mode accepted unrepresentable charge groups");
    req.allow_negligible_traces=true;
    const auto r=solve(req,gases);
    check(r.ionized && r.amounts.size()==3 && !r.amounts[0].trace && r.max_kkt_residual<=1e-8,
          "weak Ar plasma lost the ionized model or equilibrium certificate");
    near(amount(r,"Ar"),1,1e-10,"weak Ar neutral inventory");
    near(r.element_residuals_mol[argon],0,1e-10,"weak Ar atom balance");
    near(r.pressure_Pa/pressure,1,1e-10,"weak Ar pressure");
    near(r.properties.ideal_gas_volume_m3/volume,1,1e-10,"weak Ar volume");
    const double lp=std::log(pressure/standard_pressure);
    near(r.properties.entropy_J_per_K,-gas_constant*lp,1e-8,"weak Ar neutral gas entropy");
    if(g==1300) {
      check(!r.amounts[1].trace && !r.amounts[2].trace,"representable charge groups were hidden");
      for(const auto* name:{"Ar+","e-"})
        near(std::log(amount(r,name)),-.5*(g+lp),1e-9,"weak Ar log amount");
      near(amount(r,"Ar+")/amount(r,"e-"),1,1e-9,"weak Ar relative charge balance");
    } else {
      near(r.charge_residual_mol,0,0,"trace-only plasma charge residual");
      for(size_t i=1;i<3;++i)
        near(r.amounts[i].log_trace_moles,-.5*(g+lp),1e-9,"trace-only log amount");
      const auto validate=[](const Result& state,bool enabled) {
        detail::verify_ionized_charge(state,0,0,{},enabled,"invalid trace-only charge");
      };
      validate(r,true);
      rejects([&]{validate(r,false);},"strict inner state accepted trace-only charge");
      auto changed=r;
      changed.amounts[2].log_trace_moles+=.001;
      rejects([&]{validate(changed,true);},"unbalanced logs accepted as balanced zeros");
      changed=r;
      changed.amounts[1].trace=false;
      rejects([&]{validate(changed,true);},"one-sided charge trace accepted");
      changed=r;
      changed.amounts[1].log_trace_moles=changed.amounts[2].log_trace_moles=-10;
      rejects([&]{validate(changed,true);},"resolved charges accepted as traces");
      const auto rows=parse(json(r)).object.at("species").array;
      for(size_t i=1;i<3;++i) {
        check(r.amounts[i].name==gases[i].name && r.amounts[i].charge==gases[i].charge &&
              r.amounts[i].trace,"charge carrier missing its trace marker");
        check(rows.at(i).object.at("amount_mol").type=='n' && rows.at(i).object.at("trace").type=='t',
              "unrepresentable charge carrier reported as numeric");
      }
    }
  }
  // Analytic A <=> A+ + e- at p=p0 and all standard g/(RT)=0:
  // alpha^2/(1-alpha^2)=1, where alpha is the ionized atom fraction.
  Species ion{"H+",{0,1,0,0},false,{},true,0,"synthetic",1};
  Species electron{"e-",{},false,{},true,0,"synthetic",-1};
  const std::vector<Species> plasma{a,ion,electron};
  Request plasma_request{1000,100000,{0,1,0,0},{"H","H+","e-"},true};
  const auto plasma_result=solve(plasma_request,plasma);
  const double alpha=1/std::sqrt(2.0);
  near(amount(plasma_result,"H+"),alpha,1e-9,"synthetic ion amount");
  near(amount(plasma_result,"e-"),alpha,1e-9,"synthetic electron amount");
  near(amount(plasma_result,"H"),1-alpha,1e-9,"synthetic neutral amount");
  near(plasma_result.charge_residual_mol,0,1e-10,"synthetic charge balance");
  check(plasma_result.ionized && parse(json(plasma_result)).object.at("ionized").type=='t',"ionized result metadata");
  rejects([&]{auto q=plasma_request;q.ionized=false;solve(q,plasma);},"ion accepted in neutral TP");
  rejects([&]{auto q=plasma_request;q.candidates={"H","e-"};solve(q,plasma);},"ionized model without positive charges accepted");
  rejects([&]{auto q=plasma_request;q.candidates={"H","H+"};solve(q,plasma);},"ionized model without electron accepted");
  rejects([&]{auto q=plasma_request;auto bad=plasma;bad[1].condensed=true;solve(q,bad);},"charged condensed phase accepted");
  rejects([&]{auto bad=plasma;bad[2].name="bad";auto q=plasma_request;q.candidates[2]="bad";solve(q,bad);},"arbitrary atomless gas accepted");
  rejects([&]{parse_command({"--temperature","1000","--pressure-pa","100000","--species","H+=1","--candidates","H"},plasma);},"neutral CLI accepted charged starting species");
  // TV ideal gas: one mole with Cp=2.5R has U=1.5RT.
  Interval monatomic_interval{200,5000,{}};monatomic_interval.coefficients[2]=2.5;
  Species monatomic{"H",{0,1,0,0},false,{monatomic_interval},false,0,"controlled NASA9 fixture"};
  Request ideal_tv{1000,0,{0,1,0,0},{"H"},false,0.1};
  const auto ideal_tv_result=solve(ideal_tv,{monatomic});
  near(ideal_tv_result.pressure_Pa,gas_constant*1000/0.1,1e-6,"TV ideal-gas pressure");
  near(ideal_tv_result.properties.ideal_gas_volume_m3,0.1,1e-12,"TV requested volume");
  near(ideal_tv_result.properties.enthalpy_J-ideal_tv_result.pressure_Pa*0.1,1.5*gas_constant*1000,1e-7,"TV ideal-gas internal energy");
  Request plasma_tv=plasma_request;plasma_tv.volume_m3=plasma_result.properties.ideal_gas_volume_m3;plasma_tv.pressure_Pa=0;
  const auto plasma_tv_result=solve(plasma_tv,plasma);
  near(plasma_tv_result.pressure_Pa,plasma_request.pressure_Pa,1e-4,"ionized TP-to-TV pressure");
  near(amount(plasma_tv_result,"e-"),amount(plasma_result,"e-"),1e-9,"ionized TP-to-TV electron amount");
  check(plasma_tv_result.ionized && std::abs(plasma_tv_result.charge_residual_mol)<1e-10,"TV ionized charge balance");
  // A large separation between ionization potentials can make the initial
  // TV Jacobian singular even though both ion amounts are representable.
  {
    const auto he=*element_index("He"),argon=*element_index("Ar");
    ElementVector he_atoms{},ar_atoms{};
    he_atoms[he]=1;ar_atoms[argon]=1;
    const std::vector<Species> gases{
      {"He",he_atoms,false,{},true,0,"synthetic"},
      {"Ar",ar_atoms,false,{},true,0,"synthetic"},
      {"He+",he_atoms,false,{},true,280,"synthetic",1},
      {"Ar+",ar_atoms,false,{},true,180,"synthetic",1},electron};
    Request weak{1000,0,{},{"He","Ar","He+","Ar+","e-"},true,1.};
    weak.element_moles[he]=2;weak.element_moles[argon]=1;
    const auto r=solve(weak,gases);
    const double hp=amount(r,"He+"),ap=amount(r,"Ar+"),ne=amount(r,"e-");
    check(hp>0 && ap>0 && ne>0 && r.ionized && r.max_kkt_residual<=1e-8,"TV weak ionization");
    near(amount(r,"He")+hp,2,1e-9,"TV weak He balance");
    near(amount(r,"Ar")+ap,1,1e-9,"TV weak Ar balance");
    near(hp+ap,ne,1e-9*ne,"TV weak relative charge balance");
    const double electron_activity=ne*gas_constant*weak.temperature_K/(*weak.volume_m3*standard_pressure);
    near(hp*electron_activity/amount(r,"He")/std::exp(-280.),1,1e-8,"TV weak He ionization equilibrium");
    near(ap*electron_activity/amount(r,"Ar")/std::exp(-180.),1,1e-8,"TV weak Ar ionization equilibrium");
  }
  for(double invalid_volume:{0.0,-1.0,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::denorm_min()})
    rejects([&]{auto q=ideal_tv;q.volume_m3=invalid_volume;solve(q,{monatomic});},"invalid or unrepresentable TV volume accepted");
  rejects([&]{auto q=ideal_tv;q.pressure_Pa=100000;solve(q,{monatomic});},"TV accepted simultaneous nonzero input pressure");
  rejects([&]{auto q=ideal_tv;q.temperature_K=std::numeric_limits<double>::infinity();solve(q,{monatomic});},"TV accepted invalid temperature");
  const auto argon_index=element_index("Ar");
  check(argon_index.has_value() && *argon_index>=4,"missing argon registry entry");
  check(!element_index("AR") && !atomic_mass_g_mol(*element_index("Og")),"unknown symbol or mass accepted");
  Species inert{"Ar",{},false,{},true,0,"synthetic"}; inert.atoms[*argon_index]=1;
  Request argon_mix{1000,100000,{0,2,0,0},{"Ar","H2"}}; argon_mix.element_moles[*argon_index]=2;
  auto ar_result=solve(argon_mix,{inert,a2});
  near(amount(ar_result,"Ar"),2,1e-8,"argon balance");
  near(amount(ar_result,"H2"),1,1e-8,"hydrogen balance with argon");
  near(ar_result.element_residuals_mol[*argon_index],0,1e-8,"argon residual");
  check(parse(json(ar_result)).object.at("element_residuals_mol").object.count("Ar")==1,"argon residual omitted from JSON");
  auto missing_argon=argon_mix; missing_argon.candidates={"H2"};
  rejects([&]{solve(missing_argon,{inert,a2});},"argon balance without carrier accepted");
  Request ar{1000,100000,{0,2,0,0},{"H2","H"}}; auto analytic=solve(ar,{a2,a});
  double fraction=amount(analytic,"H")/(amount(analytic,"H")+amount(analytic,"H2"));
  near(fraction,(std::sqrt(5.)-1)/2,1e-8,"analytical dissociation");
  Request gas{2500,100000,{0,4,2,0},{"H2","O2","H","O","OH","H2O"}}; auto g=solve(gas,d);
  Request gas_tv=gas;gas_tv.pressure_Pa=0;gas_tv.volume_m3=g.properties.ideal_gas_volume_m3;
  const auto gt=solve(gas_tv,d);
  near(gt.pressure_Pa,gas.pressure_Pa,1e-4,"neutral TP-to-TV pressure");
  near(amount(gt,"H2O"),amount(g,"H2O"),1e-8,"neutral TP-to-TV water");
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
  Request carbon_tv=carbon;carbon_tv.pressure_Pa=0;carbon_tv.volume_m3=c.properties.ideal_gas_volume_m3;
  const auto c_tv=solve(carbon_tv,d);
  near(c_tv.pressure_Pa,carbon.pressure_Pa,1e-4,"gas-volume approximation: TP-to-TV pressure with graphite");
  near(amount(c_tv,"C(gr)"),amount(c,"C(gr)"),1e-8,"gas-volume approximation: graphite amount");
  check(c_tv.max_kkt_residual<=1e-8,"TV graphite KKT");
  near(amount(c,"CH4"),.001563839575053014,1e-9,"graphite CH4");
  near(amount(c,"H2"),1.996872320849894,1e-9,"graphite H2");
  near(amount(c,"C(gr)"),.9984361604249471,1e-9,"graphite phase");
  // The gas-only iterate needs a trace refinement before the phase stability
  // check can bring back the small amount of condensed carbon.
  {
    const std::vector<Species> phases{
      {"C",{1,0,0,0},false,{},true,16,"synthetic"},
      {"O",{0,0,1,0},false,{},true,24,"synthetic"},
      {"N",{0,0,0,1},false,{},true,0,"synthetic"},
      {"CO",{1,0,1,0},false,{},true,0,"synthetic"},
      {"CO2",{1,0,2,0},false,{},true,5,"synthetic"},
      {"C(c)",{1,0,0,0},true,{},true,0,"synthetic"}};
    const Request req{1500,standard_pressure,{1,0,1,4},{"C","O","N","CO","CO2","C(c)"}};
    const auto state=solve(req,phases);
    const double solid=amount(state,"C(c)"),co=amount(state,"CO"),co2=amount(state,"CO2");
    const double carbon_gas=amount(state,"C"),oxygen=amount(state,"O");
    const double gas=carbon_gas+oxygen+co+co2+amount(state,"N");
    check(solid>1e-3 && solid<2e-3 && state.max_kkt_residual<1e-8,"C/N/O condensed phase stability");
    // Cancel CO before summation so that the dominant gas cannot hide a trace error.
    near(carbon_gas+solid,oxygen+co2,1e-9*(oxygen+co2),"C/N/O trace balance");
    near(carbon_gas/gas,std::exp(-16.),1e-15,"C(c) vapor equilibrium");
    near(co2*gas/(co*co),std::exp(-5.),1e-11,"C(c) + CO2 equilibrium with CO");
  }
  // A small affinity violation can represent a material phase amount when a
  // trace gas controls the saturation pressure. It must not be rounded away.
  {
    const double gs=-1.0089994999391884e-6;
    const std::vector<Species> phases{
      {"Cgas",{1,0,0,0},false,{},true,0,"synthetic"},
      {"Ngas",{0,0,0,1},false,{},true,0,"synthetic"},
      {"Csolid1",{1,0,0,0},true,{},true,gs+5e-9,"synthetic"},
      {"Csolid2",{1,0,0,0},true,{},true,gs,"synthetic"}};
    for (const auto& names : std::vector<std::vector<std::string>>{
           {"Cgas","Ngas","Csolid1","Csolid2"},
           {"Cgas","Ngas","Csolid2","Csolid1"}}) {
      try {
        const auto phase_result=solve(Request{1000,100000,{1,0,0,1e-6},names},phases);
        const double expected_gas=1e-6/std::expm1(-gs);
        near(amount(phase_result,"Csolid2"),1-expected_gas,2e-6,"near-boundary stable phase");
        near(amount(phase_result,"Csolid1"),0,1e-14,"near-boundary unstable phase");
      } catch(const TPNumericalError&) {
        // A numerical refusal is acceptable until this boundary is solvable;
        // returning the gas-only composition as a validated result is not.
      }
    }
    auto boundary_phases=phases;
    boundary_phases[2].synthetic_g_rt=-std::log1p(1e-6);
    boundary_phases[3].synthetic_g_rt=boundary_phases[2].synthetic_g_rt+5e-11;
    bool indeterminate=false;
    try {
      (void)solve(Request{1000,100000,{1,0,0,1e-6},{"Cgas","Ngas","Csolid1","Csolid2"}},boundary_phases);
    } catch(const TPNumericalError& e) {
      indeterminate=std::string(e.what()).find("indeterminate")!=std::string::npos;
    }
    check(indeterminate,"near-boundary phase uncertainty was not reported");
  }
  Request carbon_with_carrier{1800,100000,{1,4,0,0},{"CH4","H2","C","C(gr)"}};
  auto c_with_carrier=solve(carbon_with_carrier,d);
  near(amount(c_with_carrier,"C(gr)"),.9984361604249471,1e-9,"graphite stable with pure carbon gas carrier");
  check(c_with_carrier.max_kkt_residual<=1e-8,"graphite KKT with pure carbon gas carrier");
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
  try { (void)solve(extreme,d); } catch(const std::runtime_error& e) { const std::string msg=e.what(); numeric_failed=(msg.find("Numerically singular equilibrium system")!=std::string::npos || msg.find("underflow in converged state")!=std::string::npos) && msg.find("cannot resolve element balances")==std::string::npos; }
  check(numeric_failed,"numerical failure diagnostic");
  std::cout<<"48 grid cases and 38 pre-fix baselines: PASS\n";
  std::cout<<"NASA9, balance, phase, references, validation: PASS\n"; return 0;
 } catch(const std::exception& e){ std::cerr<<e.what()<<'\n'; return 1; } }
