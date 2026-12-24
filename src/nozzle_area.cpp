#include "nozzle_area.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
namespace ethermo {
namespace {
NozzleAreaResult calculate(const NozzleRequest& req,const NozzleThroatResult& throat,double target,const std::function<NozzleResult(double)>& eval) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(req.budget && req.chamber.budget && req.budget!=req.chamber.budget)throw std::runtime_error("Conflicting area budgets");
 const auto* budget=req.budget?req.budget:(req.chamber.budget?req.chamber.budget:&local);
 budget->checkpoint();
 const double p0=req.chamber.pressure_Pa,pt=throat.state.exit.tp_result.pressure_Pa,jt=throat.state.mass_flux_kg_m2_s;
 if(!eval || !std::isfinite(p0)||p0<=0 || !std::isfinite(pt)||pt<=.01*p0||pt>=p0 || !std::isfinite(jt)||jt<=0 || !std::isfinite(target)||target<1)
  throw std::runtime_error("Invalid nozzle area request or throat");
 auto finish=[&](NozzleResult s,std::array<double,2> bracket,unsigned iterations, bool skipped_lower, std::array<double,2> scanned){
  const double actual=jt/s.mass_flux_kg_m2_s, residual=actual/target-1;
  if(!std::isfinite(actual)||!std::isfinite(residual)||std::abs(residual)>2e-5)throw std::runtime_error("Nozzle area residual not resolved");
  std::vector<std::string> warnings{"Search covers sampled pressures on the lower-pressure branch only. Continuity, global uniqueness and supersonic flow between samples are not established."};
  if(skipped_lower)warnings.push_back("Lower-pressure probes failed; the successful sampled interval starts at a higher pressure. Failed probes are not physical boundaries.");
  return NozzleAreaResult{std::move(s),target,actual,residual,bracket,scanned,iterations,std::move(warnings)};
 };
 if(target==1)return finish(throat.state,{pt,pt},0,false,{pt,pt});
 if(target-1<=2e-5)throw std::runtime_error("Area ratio too close to throat for resolved branch");
 const double low=std::log(.01*p0), high=std::log(pt);
 struct Sample { double x; std::optional<NozzleResult> state; };
 std::vector<Sample> samples;
 auto evaluate=[&](double x){budget->checkpoint();auto s=eval(std::exp(x));budget->checkpoint();
  if(!std::isfinite(s.mass_flux_kg_m2_s)||s.mass_flux_kg_m2_s<=0 || !std::isfinite(s.exit.tp_result.pressure_Pa)||std::abs(s.exit.tp_result.pressure_Pa/std::exp(x)-1)>1e-10)
   throw std::runtime_error("Invalid area evaluator result");
  return s;};
 constexpr unsigned n=24;
 std::optional<std::string> other_failure;
 for(unsigned i=0;i<n;++i){
  const double x=low+(high-low)*i/n;
  try{samples.push_back({x,evaluate(x)});}
  catch(const CalculationCancelled&){throw;}
  catch(const NozzleTemperatureAmbiguity&){throw;}
  catch(const PSEntropyBelowRange&){samples.push_back({x,{}});}
  catch(const std::runtime_error& e){
   if(!other_failure)other_failure=e.what();
   samples.push_back({x,{}});
  }
 }
 budget->checkpoint();
 samples.push_back({high,throat.state});
 auto first=std::find_if(samples.begin(),samples.end(),[](const Sample& s){return bool(s.state);});
 if(first==samples.end())throw std::runtime_error("Area scan has no successful probes");
 for(auto it=first;it!=samples.end();++it)if(!it->state)throw std::runtime_error("Area scan has internal failed probe");
 const auto f=[&](const NozzleResult& s){return jt/s.mass_flux_kg_m2_s/target-1;};
 // A cold probe and the first successful one can straddle a valid
 // outlet. Only a verified warm pair may bracket the requested area.
 if(req.refine_temperature_edge && !other_failure && first!=samples.begin() && f(*first->state)<0) {
  double cold=(first-1)->x;
  for(unsigned i=0;i<24 && f(*first->state)<0;++i) {
   const double mid=(cold+first->x)/2;
   try {
    auto state=evaluate(mid);
    first=samples.insert(first,Sample{mid,std::move(state)});
   } catch(const PSEntropyBelowRange&){cold=mid;}
  }
  budget->checkpoint();
 }
 // A sampled reversal prevents selecting an ambiguous branch. A small allowance
 // accounts for throat numerical resolution, not unobserved oscillations.
 for(auto it=first;it+1!=samples.end();++it)if((it+1)->state->mass_flux_kg_m2_s < it->state->mass_flux_kg_m2_s*(1-2e-6))throw std::runtime_error("Area scan is nonmonotone or ambiguous");
 std::optional<size_t> crossing;
 for(size_t i=static_cast<size_t>(first-samples.begin());i+1<samples.size();++i){
  if(f(*samples[i].state)>=0 && f(*samples[i+1].state)<=0){if(crossing)throw std::runtime_error("Area scan has multiple brackets");crossing=i;}
 }
 if(!crossing){
  const char* message="Area ratio is unreachable within successful scanned pressures";
  if(other_failure)throw std::runtime_error(std::string(message)+". Failed probe: "+*other_failure);
  if(first!=samples.begin())throw NozzleAreaTemperatureLimit(message);
  throw std::runtime_error(message);
 }
 double lo=samples[*crossing].x,hi=samples[*crossing+1].x;
 NozzleResult best=*samples[*crossing].state;double besterr=std::abs(f(best));
 if(std::abs(f(*samples[*crossing+1].state))<besterr){best=*samples[*crossing+1].state;besterr=std::abs(f(best));}
 unsigned iterations=0;
 for(;iterations<30 && besterr>1e-7;++iterations){
  double mid=(lo+hi)/2;auto s=evaluate(mid);double e=f(s);
  if(e>=0)lo=mid;else hi=mid;
  if(std::abs(e)<besterr){besterr=std::abs(e);best=std::move(s);}
 }
 const double selected=best.exit.tp_result.pressure_Pa;
 if(!(selected<pt))throw std::runtime_error("Area branch is not numerically resolved");
 return finish(std::move(best),{std::min(std::exp(lo),selected),std::max(std::exp(hi),selected)},iterations,first!=samples.begin(),{std::exp(first->x),pt});
}
}
NozzleAreaResult solve_nozzle_area_with_evaluator(const NozzleRequest& r,const NozzleThroatResult& t,double a,const std::function<NozzleResult(double)>& e){return calculate(r,t,a,e);}
NozzleAreasResult solve_nozzle_areas(const NozzleRequest& original,const std::vector<double>& ratios,const std::vector<Species>& data){
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(original.budget&&original.chamber.budget&&original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting area budgets");
 auto r=original;r.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);r.chamber.budget=r.budget;
 for(double ratio:ratios)if(!std::isfinite(ratio)||ratio<1)throw std::runtime_error("Invalid nozzle area ratio");
 auto throat=solve_nozzle_throat(r,data);
 std::vector<NozzleAreaResult> sections;sections.reserve(ratios.size());
 for(double ratio:ratios)sections.push_back(calculate(r,throat,ratio,[&](double p){r.exit_pressure_Pa=p;return solve_nozzle(r,data);}));
 return {std::move(throat),std::move(sections)};
}
}
