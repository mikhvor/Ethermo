#include "nozzle_area.hpp"
#include "command.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
template<class F> void reject(F f){try{f();}catch(const std::runtime_error&){return;}throw std::runtime_error("Expected rejection");}
int main(){try{
 // Independent NASA9 entropy and mass-flux solutions for argon. The
 // critical section is above 6000 K and the FOTH=2 outlet is below it.
 for(bool ion:{false,true}) {
  NozzleRequest hot;
  hot.chamber={9000,200000,{},{"Ar"},ion};
  if(ion)hot.chamber.candidates={"Ar","Ar+","e-"};
  hot.chamber.element_moles[element_index("Ar").value()]=1;
  hot.basis_kg=*element_basis_kg(hot.chamber.element_moles);
  hot.minimum_K=1000;hot.maximum_K=9000;hot.split_nasa_6000=true;
  const auto found=solve_nozzle_areas(hot,{2},nasa_species());
  const auto& exit=found.sections.at(0).state.exit.tp_result;
  check(found.throat.state.exit.tp_result.temperature_K>6000 &&
        std::abs(exit.temperature_K-(ion?3220.54914:3080.73977))<.02 &&
        std::abs(exit.pressure_Pa-(ion?13650.378:13708.497))<.25,"hot argon area across NASA join");
 }
 Interval interval{500,3000,{}};interval.coefficients[2]=3.5;
 Species gas{"N2",{0,0,0,2},false,{interval},false,0,"analytic"};std::vector<Species> data{gas};
 NozzleRequest req;req.chamber={2000,200000,{}, {"N2"},false};req.chamber.element_moles[3]=2;
 req.minimum_K=500;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 CalculationBudget budget(CalculationBudget::Clock::now()+std::chrono::seconds(30));req.budget=&budget;
 auto calculated=solve_nozzle_areas(req,{1,2},data);
 auto& throat=calculated.throat;
 check(calculated.sections.size()==2,"area list size");
 auto& area=calculated.sections[1];
 const double gamma=1.4,p=area.state.exit.tp_result.pressure_Pa, mach=std::sqrt(2/(gamma-1)*(std::pow(req.chamber.pressure_Pa/p,(gamma-1)/gamma)-1));
 const double analytic=(1/mach)*std::pow(2/(gamma+1)*(1+(gamma-1)/2*mach*mach),(gamma+1)/(2*(gamma-1)));
 check(mach>1 && std::abs(analytic/2-1)<.002,"analytic area and supersonic branch");
 check(std::abs(area.relative_residual)<2e-5,"residual");
 auto& critical=calculated.sections[0];check(critical.iterations==0 && critical.state.exit.tp_result.pressure_Pa==throat.state.exit.tp_result.pressure_Pa,"critical area");
 auto invalid_chamber=req;invalid_chamber.chamber.pressure_Pa=-1;
 reject([&]{solve_nozzle_areas(invalid_chamber,{1},data);});
 auto empty=solve_nozzle_areas(req,{},data);
 check(empty.sections.empty() && empty.throat.state.mass_flux_kg_m2_s>0,"empty list returns verified throat");
 reject([&]{solve_nozzle_areas(req,{.99},data);});
 reject([&]{solve_nozzle_areas(req,{1.000001},data);});
 reject([&]{solve_nozzle_areas(req,{std::numeric_limits<double>::quiet_NaN()},data);});
 reject([&]{solve_nozzle_areas(req,{1e9},data);});
 auto warm=req;warm.minimum_K=1000;
 bool thermal=false;
 try{(void)solve_nozzle_areas(warm,{4},data);}catch(const NozzleAreaTemperatureLimit&){thermal=true;}
 check(thermal,"cold gas branch did not report the temperature limit");
 auto cold=solve_nozzle_areas(req,{4},data);
 check(cold.sections[0].state.exit.tp_result.temperature_K<1000,"cooler interval did not recover the area");
 // At 1% of chamber pressure the analytic gas has not reached F/F*=9.
 // The next two probes straddle both the desired outlet and the 500 K floor.
 thermal=false;
 try{(void)solve_nozzle_areas(req,{9},data);}catch(const NozzleAreaTemperatureLimit&){thermal=true;}
 check(thermal,"cold extended scan must allow the automatic temperature retry");
 auto bounded=req;bounded.refine_temperature_edge=true;
 const auto expanded=solve_nozzle_areas(bounded,{4,9},data);
 const auto& far=expanded.sections[1];
 const auto& outlet=far.state.exit.tp_result;
 const double m=std::sqrt(5*(req.chamber.temperature_K/outlet.temperature_K-1));
 check(expanded.sections[0].warnings.size()==1 && far.warnings.at(1).find("0,1%")!=std::string::npos,
       "pressure extension warning must be local to the section");
 check(outlet.temperature_K>500 && outlet.pressure_Pa<2000 &&
       std::abs(std::pow((5+m*m)/6,3)/m-9)<.001,"analytic area below one percent");
 bounded.minimum_K=520;
 thermal=false;
 try{(void)solve_nozzle_areas(bounded,{9},data);}catch(const NozzleAreaTemperatureLimit&){thermal=true;}
 check(thermal,"pressure extension violated the temperature floor");
 auto fake=[&](double pressure){NozzleResult r{};r.exit.tp_result.pressure_Pa=pressure;r.mass_flux_kg_m2_s=pressure;return r;};
 NozzleThroatResult mock{};mock.state=fake(100000);auto simple=req;simple.chamber.pressure_Pa=200000;
 auto a=solve_nozzle_area_with_evaluator(simple,mock,2,fake);check(std::abs(a.state.exit.tp_result.pressure_Pa/50000-1)<1e-5,"synthetic root");
 // The last cold probe and the lowest successful pressure straddle
 // the outlet. Check a narrow valid interval and the opposite side.
 simple.refine_temperature_edge=true;
 for(double cutoff:{47000.,49999.8}){
  auto edge=solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){
   if(p<cutoff)throw PSEntropyBelowRange("cold");
   return fake(p);
  });
  const double outlet=edge.state.exit.tp_result.pressure_Pa;
  check(std::abs(outlet/50000-1)<2e-6 && outlet>=cutoff && edge.pressure_bracket_Pa[0]>=cutoff &&
        edge.warnings.size()==2,"cold-edge area bracket must contain only successful pressures");
 }
 thermal=false;
 try{(void)solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){
  if(p<50001)throw PSEntropyBelowRange("cold");
  return fake(p);
 });}catch(const NozzleAreaTemperatureLimit&){thermal=true;}
 check(thermal,"cold-edge search published a state beyond the temperature range");
 for(bool reverse:{false,true}){
  bool failed=false;
  try{solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){
   if(p<46000)throw PSEntropyBelowRange("cold");
   if(p<51000){
    if(!reverse)throw std::runtime_error("new numerical failure");
    auto r=fake(p);r.mass_flux_kg_m2_s+=10000;return r;
   }
   return fake(p);
  });}catch(const NozzleAreaTemperatureLimit&){throw std::runtime_error("unsafe retry after edge failure");}
  catch(const std::runtime_error& e){failed=std::string(e.what()).find(reverse?"nonmonotone":"new numerical failure")!=std::string::npos;}
  check(failed,"cold-edge search hid a failure or a flux reversal");
 }
 // Both pressure endpoints are inclusive, even when exp(log(p)) rounds down.
 for(double ratio:{50.,100.,500.}) {
  const auto found=solve_nozzle_area_with_evaluator(simple,mock,ratio,fake);
  check(std::abs(found.state.exit.tp_result.pressure_Pa*ratio/100000-1)<1e-6 &&
        found.successful_scan_range_Pa[0]>=200 && found.pressure_bracket_Pa[0]>=200 &&
        found.warnings.size()==(ratio==50?1:2),"incorrect pressure extension or endpoint");
 }
 double lowest=200000;
 reject([&]{solve_nozzle_area_with_evaluator(simple,mock,501,[&](double p){
  if(p<lowest)lowest=p;
  return fake(p);
 });});
 check(lowest==200,"pressure extension must stop at 0.1 percent");
 // A failed pressure probe for a different reason must not widen the range.
 for(bool mixed:{false,true}){
  bool failed=false;
  try{(void)solve_nozzle_area_with_evaluator(simple,mock,100,[&](double p){
   if(p<(mixed?3000:1800))throw std::runtime_error("structural failure");
   if(mixed && p<5000)throw PSEntropyBelowRange("cold");
   return fake(p);
  });}
  catch(const NozzleAreaTemperatureLimit&){throw std::runtime_error("unsafe temperature retry");}
  catch(const std::runtime_error& ex){failed=std::string(ex.what()).find("structural failure")!=std::string::npos;}
  check(failed,"missing lower-probe diagnostic");
 }
 reject([&]{solve_nozzle_area_with_evaluator(simple,mock,100,[&](double p){
  auto probe=fake(p);
  if(p<2000 && p>1600)probe.mass_flux_kg_m2_s=2500;
  return probe;
 });});
 CalculationBudget extra_budget;
 auto interrupted=simple;interrupted.budget=&extra_budget;
 bool cancelled_extra=false;
 try{solve_nozzle_area_with_evaluator(interrupted,mock,100,[&](double p){
  if(p<2000)extra_budget.cancel();
  return fake(p);
 });}catch(const CalculationCancelled&){cancelled_extra=true;}
 check(cancelled_extra,"extended scan ignored the original budget");
 auto skipped=solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){if(p<10000)throw std::runtime_error("low gap");return fake(p);});
 check(skipped.warnings.size()==2,"failed lower probes warning");
 check(skipped.pressure_bracket_Pa[0]<=skipped.state.exit.tp_result.pressure_Pa && skipped.pressure_bracket_Pa[1]>=skipped.state.exit.tp_result.pressure_Pa,"bracket contains returned state");
 const double xlo=std::log(2000.), xhi=std::log(100000.);
 const double step=(xhi-xlo)/24, upper=std::exp(xlo+step*17), lower=std::exp(xlo+step*16);
 const double target=100000/upper/(1-2e-7);
 auto endpoint=solve_nozzle_area_with_evaluator(simple,mock,target,[&](double p){auto r=fake(p);if(p>lower*(1+1e-12)&&p<upper*(1-1e-12))r.mass_flux_kg_m2_s=100000/target/(1-1e-5);return r;});
 check(std::abs(endpoint.state.exit.tp_result.pressure_Pa/upper-1)<1e-12,"endpoint selected");
 check(endpoint.pressure_bracket_Pa[0]<=endpoint.state.exit.tp_result.pressure_Pa && endpoint.pressure_bracket_Pa[1]>=endpoint.state.exit.tp_result.pressure_Pa,"discarded endpoint included in bracket");
 reject([&]{solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){if(p>30000&&p<40000)throw std::runtime_error("gap");return fake(p);});});
 reject([&]{solve_nozzle_area_with_evaluator(simple,mock,2,[&](double p){auto r=fake(p);r.mass_flux_kg_m2_s*=1+.5*std::sin(10*std::log(p));return r;});});
 CalculationBudget cancelled;cancelled.cancel();simple.budget=&cancelled;bool stopped=false;try{solve_nozzle_area_with_evaluator(simple,mock,2,fake);}catch(const CalculationCancelled&){stopped=true;}check(stopped,"cancelled");
 std::cout<<"Nozzle area tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
