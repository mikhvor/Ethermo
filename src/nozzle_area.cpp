#include "nozzle_area.hpp"
#include "nozzle_condensed.hpp"
#include "nozzle_condensed_throat.hpp"
#include "nozzle_temperature.hpp"
#include <map>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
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
 const double initial_pressure=.01*p0, minimum_pressure=.001*p0;
 if(!eval || !std::isfinite(p0)||minimum_pressure<=0 || !std::isfinite(pt)||pt<=initial_pressure||pt>=p0 || !std::isfinite(jt)||jt<=0 || !std::isfinite(target)||target<1)
  throw std::runtime_error("Invalid nozzle area request or throat");
 bool expanded=false;
 auto finish=[&](NozzleResult s,std::array<double,2> bracket,unsigned iterations, bool skipped_lower, std::array<double,2> scanned){
  const double actual=jt/s.mass_flux_kg_m2_s, residual=actual/target-1;
  if(!std::isfinite(actual)||!std::isfinite(residual)||std::abs(residual)>2e-5)throw std::runtime_error("Nozzle area residual not resolved");
  std::vector<std::string> warnings{"Search covers sampled pressures on the lower-pressure branch only. Continuity, global uniqueness and supersonic flow between samples are not established."};
  if(expanded)warnings.push_back("FOTH/DOTH. Нижняя граница поиска давления выхода снижена с 1% до 0,1% давления камеры.");
  if(skipped_lower)warnings.push_back("Lower-pressure probes failed; the successful sampled interval starts at a higher pressure. Failed probes are not physical boundaries.");
  return NozzleAreaResult{std::move(s),target,actual,residual,bracket,scanned,iterations,std::move(warnings)};
 };
 if(target==1)return finish(throat.state,{pt,pt},0,false,{pt,pt});
 check_nozzle_area_resolution(target);
 const double low=std::log(initial_pressure), high=std::log(pt), limit=std::log(minimum_pressure);
 // Preserve the actual pressure limits through the logarithmic scan.
 const auto pressure=[&](double x) {
  return x==low ? initial_pressure : x==limit ? minimum_pressure : std::exp(x);
 };
 struct Sample { double x; std::optional<NozzleResult> state; };
 std::deque<Sample> samples;
 auto evaluate=[&](double x){budget->checkpoint();const double p=pressure(x);auto s=eval(p);budget->checkpoint();
  if(!std::isfinite(s.mass_flux_kg_m2_s)||s.mass_flux_kg_m2_s<=0 || !std::isfinite(s.exit.tp_result.pressure_Pa)||std::abs(s.exit.tp_result.pressure_Pa/p-1)>1e-10)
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
 // Extend only a complete scan that never reached the target. Keep the
 // original samples so no failed probe or flux reversal can be bypassed.
 if(first==samples.begin() && std::all_of(first,samples.end(),[&](const Sample& s){return f(*s.state)<0;})) {
  expanded=true;
  constexpr unsigned extra=16;
  for(unsigned i=1;i<=extra;++i) {
   const double x=i==extra ? limit : low+(limit-low)*i/extra;
   try {
    samples.push_front({x,evaluate(x)});
    if(f(*samples.front().state)>=0)break;
   } catch(const PSEntropyBelowRange&) {
    samples.push_front({x,{}});
    break;
   }
  }
  budget->checkpoint();
  first=samples.begin();
  if(!first->state)++first;
 }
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
  throw NozzleAreaUnreachable(message);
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
 return finish(std::move(best),{std::min(pressure(lo),selected),std::max(pressure(hi),selected)},iterations,first!=samples.begin(),{pressure(first->x),pt});
}
}
NozzleAreaResult solve_nozzle_area_with_evaluator(const NozzleRequest& r,const NozzleThroatResult& t,double a,const std::function<NozzleResult(double)>& e){return calculate(r,t,a,e);}
NozzleAreasResult solve_nozzle_areas(const NozzleRequest& original,const std::vector<double>& ratios,const std::vector<Species>& data,std::vector<NozzleAreaGap>* gaps,FrozenSearch* condensed,const NozzleAreaPathCheck& check_path){
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(original.budget&&original.chamber.budget&&original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting area budgets");
 auto r=original;r.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);r.chamber.budget=r.budget;
 for(double ratio:ratios)if(!std::isfinite(ratio)||ratio<1)throw std::runtime_error("Invalid nozzle area ratio");
 if(condensed)r.maximum_K=std::min(r.maximum_K,r.chamber.temperature_K);
 auto throat=condensed ? solve_nozzle_condensed_throat(r,data,condensed) : solve_nozzle_throat(r,data);
 if(condensed)verify_condensed_section_path(r.chamber,throat.state,data,condensed->mode_label,*condensed);
 if(check_path)check_path(throat.state,true);
 // Only verified pressure probes can be reused across ratios of the
 // same chamber. A failure, bounds retry or new feed starts a new path.
 std::map<double,NozzleResult> cache;
 const auto evaluate=[&](double p) {
  r.budget->checkpoint();
  r.exit_pressure_Pa=p;
  if(!condensed)return solve_nozzle(r,data);
  const auto it=cache.find(p);
  if(it!=cache.end())return it->second;
  auto state=solve_nozzle_pure_condensed(r,data,condensed);
  if(ratios.size()>1)cache.emplace(p,state);
  return state;
 };
 std::vector<NozzleAreaResult> sections;sections.reserve(ratios.size());
 solve_nozzle_targets(ratios,gaps,[&](double ratio){
  auto area=calculate(r,throat,ratio,evaluate);
  if(condensed && ratio!=1)verify_condensed_section_path(r.chamber,area.state,data,condensed->mode_label,*condensed);
  if(check_path && ratio!=1)check_path(area.state,false);
  sections.push_back(std::move(area));
 });
 return {std::move(throat),std::move(sections)};
}
}
