#include "nozzle_frozen.hpp"
#include "flow_fixed.hpp"
#include "condensed_tp.hpp"
#include "nozzle_condensed_throat.hpp"
#include "nozzle_area.hpp"
#include "nozzle_condensed.hpp"
#include "command.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <iterator>
#include <set>
#include <stdexcept>
#include <map>
#include "dos_coordinate.hpp"
namespace ethermo {
void frozen_tfr_exit_temperature_guard_for_test(double temperature,double tfr) {
 if(!std::isfinite(temperature)||!std::isfinite(tfr)||temperature<=0||tfr<=0 || temperature<tfr-1e-6*std::max(1.0,tfr))
  throw std::runtime_error("Additional freeze-temperature crossing detected");
}
namespace {

// With frozen amounts, pressure and mixing terms are identical across a
// polynomial join. Bound both extensive jumps without canceling species,
// different joins, or an exceptional value at the boundary itself.
struct FrozenJoinError {
 double h{},s{};
 std::set<std::string> species;

 static bool discontinuous_fit(const Properties& left,const Properties& at,const Properties& right) {
  const auto discontinuous=[](double a,double b) {
   return std::abs(a-b)>1e-5*std::max({1.,std::abs(a),std::abs(b)});
  };
  return discontinuous(left.h_J_mol,at.h_J_mol) || discontinuous(left.h_J_mol,right.h_J_mol) ||
         discontinuous(left.s_J_mol_K,at.s_J_mol_K) || discontinuous(left.s_J_mol_K,right.s_J_mol_K);
 }
 void observe(const Amount& amount,const Properties& left,const Properties& at,const Properties& right) {
  const auto accumulate=[&](double& bound,double a,double b) {
   if(a==b)return;
   const auto up=[](double v){return std::nextafter(v,std::numeric_limits<double>::infinity());};
   bound=up(bound+up(amount.moles*up(std::abs(a-b))));
   if(!std::isfinite(bound))throw std::runtime_error("Frozen NASA intervals are discontinuous");
  };
  accumulate(h,left.h_J_mol,at.h_J_mol);
  accumulate(h,at.h_J_mol,right.h_J_mol);
  accumulate(s,left.s_J_mol_K,at.s_J_mol_K);
  accumulate(s,at.s_J_mol_K,right.s_J_mol_K);
  species.insert(amount.name);
 }

 bool negligible(double hscale,double sscale) const {
  // Use one machine epsilon on each sum of absolute contributions.
  // No absolute allowance: changing the mass basis scales both sides.
  constexpr double eps=std::numeric_limits<double>::epsilon();
  return h<=eps*hscale && s<=eps*sscale;
 }
 void verify(double hscale,double sscale) const {
  if(!negligible(hscale,sscale))throw std::runtime_error("Frozen NASA intervals are discontinuous");
 }
};

struct FrozenFitJump {
 const Amount* amount;
 Properties left,at,right;
};
using CoolingJoins=std::map<double,std::vector<FrozenFitJump>,std::greater<double>>;

// Follow the fixed composition from the freeze point down. A bad fit
// below the outlet must not invalidate the continuous part above it.
// At a shared boundary test all species together, including the value
// selected exactly at the join, before deciding whether it is usable.
std::string limit_frozen_cooling(const CoolingJoins& jumps,NozzleRequest& r,FrozenJoinError& allowed,
                                 double hscale,double sscale,FrozenSearch& search,const CalculationBudget& budget) {
 for(const auto& [t,changes]:jumps) {
  budget.checkpoint();
  auto across=allowed;
  for(const auto& j:changes)across.observe(*j.amount,j.left,j.at,j.right);
  if(across.negligible(hscale,sscale)) {
   allowed=std::move(across);
   continue;
  }
  auto endpoint=allowed;
  std::string names;
  for(const auto& j:changes) {
   if(FrozenJoinError::discontinuous_fit(j.at,j.at,j.right))
    endpoint.observe(*j.amount,j.at,j.at,j.right);
   if(!names.empty())names+=", ";
   names+=j.amount->name;
  }
  const bool include=endpoint.negligible(hscale,sscale);
  if(include)allowed=std::move(endpoint);
  r.minimum_K=include ? t : std::nextafter(t,r.chamber.temperature_K);
  constexpr double eps=std::numeric_limits<double>::epsilon();
  const auto property=across.h>eps*hscale ? (across.s>eps*sscale ? "энтальпии и энтропии" : "энтальпии") : "энтропии";
  const auto text="Frex Incomp END. При "+report_coordinate(t)+" К у "+names+" скачок "+property+
                  ". Замороженный участок проверяется только "+(include ? "до этой границы включительно." : "выше этой границы.");
  search.warn(text);
  return text;
 }
 return {};
}
// The residual is positive on the cold side of either root (area
// or throat enthalpy). Refine only a verified temperature-limited edge.
template<class Sample,class Evaluate>
bool refine_cold_edge(std::vector<Sample>& samples,double high,Evaluate evaluate) {
 auto first=std::find_if(samples.begin(),samples.end(),[](const Sample& s){return bool(s.state);});
 if(first==samples.begin())return false;
 double left=std::prev(first)->x,right=first==samples.end()?high:first->x;
 for(unsigned i=0;i<32;++i) {
  const double x=left+(right-left)/2;
  if(!(left<x && x<right))break;
  try {
   auto sample=evaluate(x);
   if(sample.f>=0) {
    samples.insert(first,std::move(sample));
    return true;
   }
   right=x;
  } catch(const FrozenColdLimit&){left=x;}
    catch(const PSEntropyBelowRange&){left=x;}
 }
 return false;
}

FrozenNozzleResult solve_frozen_impl(NozzleRequest r,const std::vector<Species>& data,bool bidirectional,double origin_h,FrozenFlowOptions options={},const Result* throat=nullptr) {
 const bool condensed=options.condensed;
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 if(r.budget && r.chamber.budget && r.budget!=r.chamber.budget)throw std::runtime_error("Conflicting frozen nozzle budgets");
 const auto* budget=r.budget?r.budget:(r.chamber.budget?r.chamber.budget:&local);budget->checkpoint();
 const auto& q=r.chamber;
 if(q.volume_m3||!std::isfinite(q.temperature_K)||!std::isfinite(q.pressure_Pa)||!std::isfinite(r.exit_pressure_Pa)||
    q.pressure_Pa<=0||r.exit_pressure_Pa<=0||(!bidirectional&&r.exit_pressure_Pa>=q.pressure_Pa)||r.exit_pressure_Pa==q.pressure_Pa||!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||
    r.minimum_K<=0||r.minimum_K>=q.temperature_K||r.maximum_K<q.temperature_K||!std::isfinite(r.basis_kg)||r.basis_kg<=0)
  throw std::runtime_error("Invalid frozen nozzle request");
 const bool uphill=r.exit_pressure_Pa>q.pressure_Pa;
 const auto mass=element_basis_kg(q.element_moles);if(!mass||std::abs(*mass/r.basis_kg-1)>1e-9)throw std::runtime_error("Frozen nozzle mass basis mismatch");
 auto request=q;request.budget=budget;
 // At a verified throat use exactly the reported composition. Solving
 // the same TP problem again can change small amounts by a few ulps.
 auto chamber=throat ? *throat : options.search ? options.search->inlet_state(request,data) : solve(request,data);
 if(chamber.ideal_solution_model||chamber.ionized!=q.ionized||chamber.temperature_K!=q.temperature_K||chamber.pressure_Pa!=q.pressure_Pa||
    !std::isfinite(chamber.max_kkt_residual)||chamber.max_kkt_residual<0||chamber.max_kkt_residual>1e-8)throw std::runtime_error("Frozen nozzle invalid equilibrium chamber");
 std::string limiting_fit;
 // Only phases present at the freeze point continue downstream. If a
 // liquid fit starts above the automatic floor, search its covered part.
 if(((options.automatic_bounds && r.minimum_K==300) || (options.condensed && options.search)) && !uphill) {
  const double requested_minimum=r.minimum_K;
  for(const auto& a:chamber.amounts)if(a.moles>0) {
   budget->checkpoint();
   const auto& fits=find_species(data,a.name).intervals;
   if(!fits.empty() && fits.front().minimum_K>=r.minimum_K) {
    // A user limit exactly at the fit boundary has the same coverage
    // as a colder bound clipped to the first available temperature.
    r.minimum_K=fits.front().minimum_K;
    if(options.search && options.search->saturation.chamber)limiting_fit=a.name;
   }
  }
  if(r.minimum_K>=q.temperature_K)throw std::runtime_error("Frozen NASA interval has a gap");
  if(r.minimum_K>requested_minimum && options.search)
   options.search->warn("Frex. Нижняя граница замороженного участка ограничена данными активных веществ до "+
                        std::to_string(r.minimum_K)+" К.");
 }
 // PA above the critical pressure starts from the frozen throat
 // and searches towards higher temperatures. Only species present at
 // the throat constrain this branch, even for an explicitly bounded run.
 const bool warm_path=uphill && condensed && options.search && &data==&nasa_species();
 if(warm_path) {
  std::string limiting_phase;
  for(const auto& a:chamber.amounts)if(a.moles>0) {
   budget->checkpoint();
   const auto& fits=find_species(data,a.name).intervals;
   if(!fits.empty() && fits.back().maximum_K<r.maximum_K) {
    r.maximum_K=fits.back().maximum_K;
    limiting_phase=a.name;
   }
  }
  if(r.maximum_K<=q.temperature_K)throw std::runtime_error("Frozen NASA interval has a gap");
  if(!limiting_phase.empty())options.search->warn("Frex. Для давления выше критического поиск от горла ограничен таблицей "+
                                                 limiting_phase+" до "+std::to_string(r.maximum_K)+" К.");
 }
 const double high_temperature=uphill?r.maximum_K:q.temperature_K;
 const double low_temperature=warm_path?q.temperature_K:r.minimum_K;
 const auto products=detail::flow_products(q.candidates,q.fixed_species,data);
 std::set<std::string> candidates(products.begin(),products.end()),seen;
 if(candidates.size()!=products.size())throw std::runtime_error("Duplicate chamber candidate");
 detail::verify_flow_fixed(q.fixed_species,chamber);
 ElementVector atoms{};double total=0,pos=0,neg=0;
 FrozenJoinError joins;
 CoolingJoins cooling;
 const bool overlay=options.search && options.search->incomp_overlay;
 for(const auto& a:chamber.amounts) {
  budget->checkpoint();const auto& sp=find_species(data,a.name);
  if(!candidates.count(a.name)||!seen.insert(a.name).second||a.condensed!=sp.condensed||a.charge!=sp.charge||a.solution_group||!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Invalid frozen composition");
  if(a.moles==0)continue;
  if(a.condensed && a.charge)throw std::runtime_error("Frozen charged condensate is unsupported");
  if(a.condensed && !condensed)throw std::runtime_error("Frozen nozzle requires gas-only chamber");
  if(!a.condensed)total+=a.moles;
  for(size_t i=0;i<element_count;++i)atoms[i]+=a.moles*sp.atoms[i];
  const double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
  if(sp.synthetic)throw std::runtime_error("Frozen flow requires NASA data");
  // nasa_properties selects the last matching interval in the original order.
  // Sorting a copy would hide a switch inside an overlap or an out-of-order
  // entry; reject both before using the continuous-branch checks below.
  const auto& ranges=sp.intervals;
  for(size_t i=0;i<ranges.size();++i) {
   const auto& v=ranges[i];
   if(!std::isfinite(v.minimum_K)||!std::isfinite(v.maximum_K)||v.minimum_K<=0||v.maximum_K<=v.minimum_K)
    throw std::runtime_error("Frozen NASA interval bounds invalid");
   if(i && v.minimum_K<ranges[i-1].maximum_K)
    throw std::runtime_error("Frozen NASA intervals overlap or are out of order");
   // A selected fit at a join may differ from either side. At the
   // endpoints inspect only the side inside the requested interval.
   const double boundary=v.minimum_K;
   if(i && boundary==ranges[i-1].maximum_K && boundary<=high_temperature &&
      (boundary>low_temperature || (overlay && boundary==low_temperature))) {
    const auto at=nasa_properties(sp,boundary);
    const auto left=nasa_properties(sp,std::nextafter(boundary,low_temperature));
    const auto right=nasa_properties(sp,std::nextafter(boundary,high_temperature));
    if(FrozenJoinError::discontinuous_fit(left,at,right)) {
     if(!overlay)throw std::runtime_error("Frozen NASA intervals are discontinuous");
     if(uphill)joins.observe(a,left,at,right);
     else cooling[boundary].push_back({&a,left,at,right});
    }
   }
  }
  double covered=low_temperature;
  for(const auto& v:ranges) {
   if(v.maximum_K<covered)continue;
   if(v.minimum_K>covered)break;
   covered=std::max(covered,v.maximum_K);if(covered>=high_temperature)break;
  }
  if(covered<high_temperature)throw std::runtime_error("Frozen NASA interval has a gap");
 }
 if(!std::isfinite(total)||total<=0||!std::isfinite(pos)||!std::isfinite(neg))throw std::runtime_error("Invalid frozen gas amount or charge");
 for(size_t i=0;i<element_count;++i)if(!std::isfinite(q.element_moles[i])||q.element_moles[i]<0||!std::isfinite(atoms[i])||(q.element_moles[i]==0?atoms[i]!=0:std::abs(atoms[i]/q.element_moles[i]-1)>1e-9))throw std::runtime_error("Frozen element balance failed");
 if((!q.ionized&&(pos!=0||neg!=0))||(q.ionized&&(std::max(pos,neg)<=0||std::abs(pos-neg)>1e-9*std::max(pos,neg))))throw std::runtime_error("Frozen charge balance failed");
 struct Props {double h{},s{},cp{},hscale{},sscale{},v{};};
 auto properties=[&](double t,double p) {
  budget->checkpoint();Props z;
  for(const auto& a:chamber.amounts)if(a.moles>0) {
   auto n=nasa_properties(find_species(data,a.name),t);
   if(!std::isfinite(n.cp_J_mol_K)||n.cp_J_mol_K<=0)throw std::runtime_error("Frozen heat capacity invalid");
   const double mixing=a.condensed?0.:gas_constant*(std::log(a.moles)-std::log(total)+std::log(p)-std::log(standard_pressure));
   const double h=a.moles*n.h_J_mol,s=a.moles*(n.s_J_mol_K-mixing);
   if(!std::isfinite(h)||!std::isfinite(s))throw std::runtime_error("Frozen properties overflow");
   z.h+=h;z.s+=s;z.cp+=a.moles*n.cp_J_mol_K;z.hscale+=std::abs(h);z.sscale+=std::abs(s);
  }
  z.v=total*gas_constant*t/p;
  if(!std::isfinite(z.h)||!std::isfinite(z.s)||!std::isfinite(z.cp)||z.cp<=0||!std::isfinite(z.hscale)||!std::isfinite(z.sscale)||!std::isfinite(z.v)||z.v<=0)throw std::runtime_error("Frozen properties invalid");return z;
 };
 auto initial=properties(q.temperature_K,q.pressure_Pa);
 std::string cold_limit;
 if(!cooling.empty()) {
  cold_limit=limit_frozen_cooling(cooling,r,joins,initial.hscale,initial.sscale,*options.search,*budget);
  if(r.minimum_K>=q.temperature_K)throw FrozenFitLimit(cold_limit);
 }
 joins.verify(initial.hscale,initial.sscale);
 if(!std::isfinite(chamber.properties.enthalpy_J)||!std::isfinite(chamber.properties.entropy_J_per_K)||!std::isfinite(chamber.properties.ideal_gas_volume_m3)||
    std::abs(initial.h-chamber.properties.enthalpy_J)>1e-9*std::max(1.0,initial.hscale)||std::abs(initial.s-chamber.properties.entropy_J_per_K)>1e-9*std::max(1.0,initial.sscale)||
    std::abs(initial.v/chamber.properties.ideal_gas_volume_m3-1)>1e-9)throw std::runtime_error("Frozen chamber properties mismatch");
 double lo=uphill?q.temperature_K:r.minimum_K,hi=uphill?r.maximum_K:q.temperature_K;
 auto lower=properties(lo,r.exit_pressure_Pa),upper=properties(hi,r.exit_pressure_Pa);
 if(!uphill && lower.s>initial.s) {
  if(!cold_limit.empty())throw FrozenFitLimit(cold_limit);
  if(!limiting_fit.empty())
   throw FrozenFitLimit("Frex. Выход не найден до нижней границы таблицы "+limiting_fit+
                        " при "+report_coordinate(r.minimum_K)+" К. Продолжение замороженного состава ниже этой границы не проверено.");
  throw FrozenColdLimit("Frozen entropy root not bracketed");
 }
 if(lower.s>initial.s||upper.s<=initial.s)throw std::runtime_error("Frozen entropy root not bracketed");
 unsigned iterations=0;double t=lo;Props state=lower;
 for(;iterations<100;++iterations){budget->checkpoint();t=lo+(hi-lo)/2;state=properties(t,r.exit_pressure_Pa);if(state.s<initial.s)lo=t;else hi=t;if(hi-lo<=1e-12*std::max(1.0,t))break;}
 const double residual=state.s-initial.s,delta=(bidirectional?origin_h:initial.h)-state.h;
 joins.verify(state.hscale,state.sscale);
 const double entropy_error=std::abs(residual)+joins.s;
 if(!std::isfinite(delta)||delta<=0||entropy_error>1e-10*std::max({1.0,initial.sscale,state.sscale}))throw std::runtime_error("Frozen entropy or enthalpy residual failed");
 const double eps=std::numeric_limits<double>::epsilon(),error=8*r.maximum_K*(entropy_error+128*eps*std::max(initial.sscale,state.sscale))+128*eps*(initial.hscale+state.hscale+std::abs(delta))+joins.h;
 if(!std::isfinite(error)||error/delta>1e-4)throw std::runtime_error("Frozen speed precision insufficient");
 const double speed=std::sqrt(2*delta/r.basis_kg),area=state.v/r.basis_kg/speed,flux=1/area,vacuum=speed+r.exit_pressure_Pa*area,isp=vacuum/9.80665;
 if(!std::isfinite(speed)||speed<=0||!std::isfinite(area)||area<=0||!std::isfinite(flux)||!std::isfinite(vacuum)||!std::isfinite(isp))throw std::runtime_error("Frozen flow properties invalid");
 FrozenNozzleState exit{t,r.exit_pressure_Pa,chamber.amounts,state.h,state.s,state.v};
 for(const auto& name:joins.species)
  options.search->warn("Frex Incomp END. "+name+". Влияние стыка таблиц на энтальпию и энтропию смеси пренебрежимо мало. Вещество сохранено в замороженном составе.");
 std::string warning=condensed?"Gas and condensed phases are frozen":"Gas composition is frozen";
 warning+=bidirectional?" at the equilibrium throat":" at chamber equilibrium";
 warning+="; exit is not an equilibrium solution. Heat capacities were checked only at sampled temperatures; monotonicity and uniqueness are not established. NASA interval continuity was checked at boundaries.";
 return {std::move(chamber),std::move(exit),residual,speed,flux,area,vacuum,isp,{lo,hi},iterations+1,{std::move(warning)}};
}
// A specified pressure does not require a pressure scan. Extend only
// when the lower endpoint excludes the entropy root on expansion.
FrozenNozzleResult frozen_pressure(NozzleRequest r,const std::vector<Species>& data,bool from_throat,
                                   double origin_h,FrozenFlowOptions options,const Result* throat=nullptr) {
 const bool retry=options.automatic_bounds && r.minimum_K==1000 && r.chamber.temperature_K>300 &&
                  r.exit_pressure_Pa<r.chamber.pressure_Pa;
 if(!retry || r.chamber.temperature_K>r.minimum_K) {
  try {return solve_frozen_impl(r,data,from_throat,origin_h,options,throat);}
  catch(const FrozenColdLimit&){if(!retry)throw;}
 }
 r.budget->checkpoint();
 r.minimum_K=300;
 auto result=solve_frozen_impl(r,data,from_throat,origin_h,options,throat);
 result.expanded_bounds=true;
 return result;
}
}
FrozenNozzleResult solve_nozzle_frozen_chamber(const NozzleRequest& original,const std::vector<Species>& data,FrozenFlowOptions options) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 auto r=original;
 if(!r.budget)r.budget=r.chamber.budget?r.chamber.budget:&local;
 return frozen_pressure(r,data,false,0,options);
}

std::optional<std::array<double,2>> frozen_temperature_scan_for_test(double start,double initial,const std::vector<double>& probes,const std::function<double(double)>& eval) {
 if(!eval||!std::isfinite(start)||!std::isfinite(initial)||initial<=0)throw std::runtime_error("Invalid freeze scan");
 double previous=start;
 for(double target:probes){
  if(!std::isfinite(target)||target>previous)throw std::runtime_error("Invalid freeze scan order");
  if(target==previous)continue;
  double lower=target,attempt=target;
  bool completed=false;
  for(unsigned i=0;i<48;++i){
   try {
    double f=eval(attempt);if(!std::isfinite(f))throw std::runtime_error("Nonfinite freeze scan");
    if(f<=0)return std::array<double,2>{attempt,previous};
    previous=attempt;
    if(attempt==target){completed=true;break;}
    attempt=lower;
   } catch(const CalculationCancelled&){throw;} catch(const std::runtime_error&) {
    lower=attempt;
    attempt=lower+(previous-lower)/2;
    if(!(attempt>lower&&attempt<previous))break;
   }
  }
  if(!completed)throw std::runtime_error("Freeze-temperature scan could not resolve failed probe");
 }
 return std::nullopt;
}

namespace {
// A saturated inlet must retain its vapor fraction. Check the equilibrium
// part up to the last state before freezing, including polynomial joins.
void verify_saturated_path(const Request& inlet,NozzleResult& flow,const std::vector<Species>& data,
                           FrozenFlowOptions options) {
 if(!options.search || !options.search->saturation.chamber)return;
 const auto count=flow.warnings.size();
 verify_condensed_section_path(inlet,flow,data,"Frex",*options.search);
 for(auto i=count;i<flow.warnings.size();++i)options.search->warn(flow.warnings[i]);
}

// The equilibrium expansion can only cool. An inactive liquid fit
// (e.g. Na(L) ending at 2300 K) need not extend above the chamber.
// The frozen pressure search has its own bounds and fit checks.
void equilibrium_bounds(NozzleRequest& q,const std::vector<Species>& data,FrozenFlowOptions options) {
 if(options.search)q.minimum_K=std::max(q.minimum_K,options.search->equilibrium_floor_K);
 if(!(q.maximum_K>q.chamber.temperature_K))return;
 if(options.condensed || (options.search && &data==&nasa_species() &&
    std::any_of(q.chamber.candidates.begin(),q.chamber.candidates.end(),
                [&](const auto& name){return find_species(data,name).condensed;})))
  q.maximum_K=q.chamber.temperature_K;
}

// The equilibrium throat and the frozen downstream scan share the
// caller's deadline. A gap between successful probes is never bridged.
NozzleThroatResult frozen_throat(NozzleRequest q,const std::vector<Species>& data,FrozenFlowOptions options) {
 equilibrium_bounds(q,data,options);
 const auto estimate=[&] {
  if(!options.condensed && !(options.search && options.search->allow_condensation))
   return solve_nozzle_throat(q,data);
  auto throat=solve_nozzle_condensed_throat(q,data,options.search);
  if(options.condensed)verify_saturated_path(q.chamber,throat.state,data,options);
  else {
   // Cold probes may contain liquid. The gas Tfr branch still requires
   // a verified gas reference state, including the path to the maximum.
   for(const auto& a:throat.state.exit.tp_result.amounts)
    if(a.condensed && (a.moles>0 || a.trace))
     throw std::runtime_error("Frex с Tfr. В равновесном горле появился конденсат "+a.name+".");
   verify_condensed_section_path(q.chamber,throat.state,data,"Frex",*options.search);
  }
  return throat;
 };
 const double retry_floor=options.search ? std::max(300.,options.search->equilibrium_floor_K) : 300.;
 const bool can_retry=options.automatic_bounds && q.minimum_K==1000 &&
                      retry_floor<q.minimum_K && q.chamber.temperature_K>retry_floor;
 if(options.search && !can_retry)q.refine_temperature_edge=true;
 if(!can_retry || q.chamber.temperature_K>q.minimum_K) {
  try {return estimate();}
  catch(const NozzleThroatTemperatureLimit&){if(!can_retry)throw;}
  catch(const NozzleThroatScanMiss&){if(!can_retry)throw;}
 }
 q.budget->checkpoint();
 q.minimum_K=retry_floor;
 q.refine_temperature_edge=true;
 if(options.search)options.search->warn("Frex. В исходных границах максимум расхода не найден. Повторный поиск горла от "+
                                       (retry_floor==300 ? std::string("300") : std::to_string(retry_floor))+
                                       " К в пределах общего времени расчёта.");
 return estimate();
}

// The same equilibrium phase checks apply before freezing in a PA
// request and while finding an area ratio along the Tfr trajectory.
NozzleResult before_freezing(NozzleRequest q,const std::vector<Species>& data,FrozenFlowOptions options) {
 equilibrium_bounds(q,data,options);
 if(!options.condensed) {
  // A low-temperature equilibrium probe can fail even when the
  // requested gas exit is in the original 1000 K bracket.
  if(options.automatic_bounds && q.minimum_K<1000 && q.chamber.temperature_K>1000) {
   auto standard=q;
   standard.minimum_K=1000;
   try {return solve_nozzle(standard,data);}
   catch(const PSEntropyBelowRange&){q.budget->checkpoint();}
  }
  return solve_nozzle(q,data);
 }
 auto result=solve_nozzle_pure_condensed(q,data,options.search);
 // Area searches also call this for discarded pressure probes. Keep
 // path diagnostics on the section so only selected exits report them.
 if(options.search && options.search->saturation.chamber)
  verify_condensed_section_path(q.chamber,result,data,"Frex",*options.search);
 for(auto& text:result.warnings) {
  const std::string old="Freezing is not modeled.";
  if(const auto pos=text.find(old);pos!=std::string::npos)
   text.replace(pos,old.size(),"This exit precedes the freeze point or the specified Tfr is not reached.");
 }
 return result;
}

void checked_freeze_state(const Result& state,const Request& q,const std::vector<Species>& data,
                          FrozenFlowOptions options,const Result* chamber=nullptr) {
 if(!options.condensed) {
  verify_nozzle_equilibrium(state,q,data,q.budget);
  return;
 }
 verify_condensed_nozzle_equilibrium(state,q,data,q.budget);
 // A pure vapor can reach Tfr on either side of the onset. The
 // saturation path is verified before this freeze point is used.
 if(options.search && options.search->saturation.chamber && options.search->allow_condensation)return;
 const auto phases=[](const Result& x) {
  std::set<std::string> active;
  for(const auto& a:x.amounts)if(a.condensed && a.moles>0)active.insert(a.name);
  return active;
 };
 const auto active=phases(state);
 if(active.empty() || (chamber && active!=phases(*chamber)))
  throw std::runtime_error("Tfr: при поиске давления замораживания изменился набор активных конденсатов.");
}

void tfr_temperature_bounds(NozzleRequest& r,FrozenFlowOptions options) {
 if(!options.automatic_bounds || r.minimum_K!=1000)return;
 r.minimum_K=300;
 if(options.search && !options.condensed)
  options.search->warn("Frex с Tfr. Поиск выхода от 300 К в пределах общего времени расчёта.");
}

NozzleResult equilibrium_to_tfr(NozzleRequest q,double tfr,const std::vector<Species>& data,FrozenFlowOptions options) {
 const double t0=q.chamber.temperature_K;
 if(options.condensed)return before_freezing(q,data,options);
 // The equilibrium path is needed only down to the freezing temperature.
 // Extending P,S to much colder temperatures may encounter condensed phases
 // after freeze and incorrectly reject an otherwise valid gas-only path.
 if(tfr>0&&tfr<t0)q.minimum_K=std::max(q.minimum_K,tfr-std::max(25.0,.02*tfr));
 if(q.minimum_K>=t0)throw std::runtime_error("Freeze-temperature search interval is unresolved");
 // Narrow the lower P,S endpoint toward Tfr only to resolve an unsuitable
 // cold endpoint. Each retry uses the same equilibrium solver and budget;
 // failure is never interpreted as a phase boundary or a valid state.
 if(options.search)q.minimum_K=std::max(q.minimum_K,options.search->equilibrium_floor_K);
 double lower=q.minimum_K,upper=t0;
 for(unsigned i=0;;++i){
  try{return before_freezing(q,data,options);}catch(const CalculationCancelled&){throw;}catch(const std::runtime_error& e){
   if(!(tfr>0 && (tfr<t0 || (options.search && &data==&nasa_species()))) || i>=40)throw;
   const std::string message=e.what();
   if(message.find("P,S does not support positive condensed phases")!=std::string::npos)lower=q.minimum_K;
   else if(message.find("P,S entropy root is not bracketed")!=std::string::npos)upper=q.minimum_K;
   else throw;
   const double next=lower+(upper-lower)/2;
   if(!(next>lower&&next<upper))throw;
   q.minimum_K=next;
  }
 }
}

FrozenTemperatureSections temperature_sections(const NozzleRequest& original,double tfr,const std::vector<double>& pressures,
                                                 const std::vector<Species>& data,FrozenFlowOptions options,bool locate_only) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(20));
 if(original.budget&&original.chamber.budget&&original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting freeze-temperature budgets");
 auto r=original;r.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);r.chamber.budget=r.budget;
 r.budget->checkpoint();
 const double p0=r.chamber.pressure_Pa,t0=r.chamber.temperature_K;
 if(pressures.empty()||!std::isfinite(tfr)||tfr<0||!std::isfinite(p0)||p0<=0||!std::isfinite(t0)||t0<=0)throw std::runtime_error("Invalid freeze-temperature request");
 for(double p:pressures)if(!std::isfinite(p)||p<=0||p>=p0)throw std::runtime_error("Invalid freeze-temperature exit pressure");
 if(tfr>0)tfr_temperature_bounds(r,options);
 auto evaluate=[&](double p) {
  r.budget->checkpoint();
  auto q=r;q.exit_pressure_Pa=p;
  return equilibrium_to_tfr(q,tfr,data,options);
 };
 FrozenTemperatureSections result;
 result.warnings.push_back("Freeze-temperature search samples a finite pressure interval; continuity and global uniqueness are not established.");
 if(tfr==0||tfr==t0) {
  for(double p:pressures)options.append_pressure(p,[&] {
   auto q=r;q.exit_pressure_Pa=p;
   result.sections.push_back({{},solve_nozzle_frozen_chamber(q,data,options)});
  });
  result.warnings.push_back("Freeze temperature is zero or equals chamber temperature; composition freezes in the chamber.");return result;
 }
 // A missing phase at Tfr need not invalidate an upstream equilibrium
 // exit. before_freezing verifies the active phases at chamber and exit.
 bool unavailable=false;
 if(options.condensed && tfr<t0)for(const auto& name:r.chamber.candidates) {
  r.budget->checkpoint();
  const auto& row=find_species(data,name);
  if(row.condensed && !thermo_interval_at(row,tfr)) {
   unavailable=true;
   if(options.search)options.search->warn("Frex. Для "+name+" нет данных при Tfr. Допустим только равновесный выход выше Tfr с сохранением активных фаз.");
   break;
  }
 }
 if(tfr>t0 || ((options.condensed || options.search) && tfr<r.minimum_K) ||
    (options.search && tfr<options.search->equilibrium_floor_K) || unavailable) {
  if(locate_only)return result;
  for(double p:pressures)options.append_pressure(p,[&] {
   auto exit=evaluate(p);
   if(tfr<t0 && exit.exit.tp_result.temperature_K<=tfr)
    throw std::runtime_error("Frex. Равновесный выход не выше недоступной температуры Tfr.");
   result.sections.push_back({std::move(exit),{}});
  });
  result.warnings.push_back("Tfr is outside the accessible temperature interval. Requested exits remain in equilibrium.");return result;
 }
 // Close to the chamber, the velocity at the freeze point is not resolved
 // accurately enough for solve_nozzle. Find its equilibrium TP state from
 // entropy directly; no velocity or mass flux is invented for this point.
 // With FIX, solve for pressure at the requested Tfr directly. The
 // remaining reactions must freeze at Tfr even if a nearby equilibrium
 // temperature already satisfies the outlet iteration tolerance.
 if(options.condensed || locate_only || !r.chamber.fixed_species.empty() || (t0-tfr)/t0<=1e-4) {
  auto chamber_request=r.chamber;chamber_request.budget=r.budget;
  if(chamber_request.volume_m3)throw std::runtime_error("Freeze temperature requires TP");
  auto chamber=options.search ? options.search->inlet_state(chamber_request,data) : solve(chamber_request,data);
  checked_freeze_state(chamber,chamber_request,data,options);
  auto mass=element_basis_kg(chamber_request.element_moles);
  if(!mass||!std::isfinite(r.basis_kg)||r.basis_kg<=0||std::abs(*mass/r.basis_kg-1)>1e-9)throw std::runtime_error("Freeze temperature mass basis mismatch");
  if(!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||tfr<r.minimum_K||r.maximum_K<t0)throw std::runtime_error("Freeze temperature data interval invalid");
  // Endpoint TP probes cannot detect a hidden NASA gap or discontinuity.
  // Apply exactly the P,S candidate-interval validation over the entire
  // intervening temperature range, including inactive compatible phases.
  if(!options.condensed)for(const auto& name:detail::flow_products(chamber_request.candidates,chamber_request.fixed_species,data)){r.budget->checkpoint();validate_ps_species_intervals(find_species(data,name),tfr,t0);}
  const bool saturated=options.search && options.search->saturation.chamber;
  const double minp=*std::min_element(pressures.begin(),pressures.end());
  double hi{},lo{},flo{};
  Result low_state;
  bool bracketed=false;
  // A probe at (Tfr, chamber pressure) need not lie on the expansion
  // isentrope. Liquid in such a probe only contributes to its entropy.
  const bool gas_path=locate_only && !options.condensed && options.search && options.search->allow_condensation;
  bool liquid_probe=false;
  auto trial=[&](double p) {
   r.budget->checkpoint();
   auto q=chamber_request;q.temperature_K=tfr;q.pressure_Pa=p;
   auto v=solve(q,data);
   if(gas_path && std::any_of(v.amounts.begin(),v.amounts.end(),
                              [](const auto& a){return a.condensed && a.moles>0;})) {
    verify_condensed_nozzle_equilibrium(v,q,data,r.budget);
    liquid_probe=true;
   } else checked_freeze_state(v,q,data,options,&chamber);
   return v;
  };
  if(saturated) {
   low_state=options.search->saturation.at_temperature(chamber_request,tfr,data);
   auto q=chamber_request;
   q.temperature_K=tfr;
   q.pressure_Pa=low_state.pressure_Pa;
   checked_freeze_state(low_state,q,data,options,&chamber);
   flo=low_state.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K;
   if(!(q.pressure_Pa>0 && q.pressure_Pa<p0) || !std::isfinite(flo))
    throw std::runtime_error("Frex. Не подтверждено насыщение при Tfr.");
   lo=hi=std::log(q.pressure_Pa);
   bracketed=q.pressure_Pa>=minp;
  } else {
   auto hi_state=trial(p0);const double fhi=hi_state.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K;
   if(!std::isfinite(fhi)||fhi>=0)throw std::runtime_error("Freeze temperature upper entropy sign unresolved");
   hi=std::log(p0);lo=hi;low_state=hi_state;flo=fhi;
   for(unsigned i=1;i<=64;++i){lo=std::log(p0)+(std::log(minp)-std::log(p0))*i/64;low_state=trial(std::exp(lo));flo=low_state.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K;if(!std::isfinite(flo))throw std::runtime_error("Freeze entropy residual invalid");if(flo>=0){bracketed=true;break;}hi=lo;}
  }
  if(!bracketed && locate_only)return result;
  if(!bracketed) {
   for(double p:pressures)options.append_pressure(p,[&] {
    auto e=evaluate(p);
    if(e.exit.tp_result.temperature_K<=tfr)throw std::runtime_error("Freeze-temperature crossing unresolved between probes");
    result.sections.push_back({std::move(e),{}});
   });
   result.warnings.push_back("Freeze temperature was not reached on sampled pressures; states between samples remain unverified.");
   return result;
  }
  if(!saturated)for(unsigned i=0;i<60;++i){const double mid=(lo+hi)/2;auto v=trial(std::exp(mid));const double f=v.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K;if(f>=0){lo=mid;low_state=std::move(v);flo=f;}else hi=mid;if(hi-lo<1e-12)break;}
  const double pf=low_state.pressure_Pa,scale=std::max(1.0,std::abs(chamber.properties.entropy_J_per_K));
  if(std::abs(flo)>1e-9*scale)throw std::runtime_error("Freeze entropy residual unresolved");
  if(saturated || gas_path) {
   if(gas_path) {
    auto q=chamber_request;q.temperature_K=tfr;q.pressure_Pa=pf;
    checked_freeze_state(low_state,q,data,options,&chamber);
   }
   NozzleResult path{};
   path.chamber=chamber;
   path.exit.tp_result=low_state;
   path.exit.entropy_residual_J_per_K=flo;
   path.exit.entropy_scale_J_per_K=scale;
   verify_condensed_section_path(chamber_request,path,data,"Frex",*options.search);
   for(const auto& warning:path.warnings)options.search->warn(warning);
  }
  result.pressure_bracket_Pa=std::array<double,2>{std::min(std::exp(lo),pf),std::max(std::exp(hi),pf)};
  if(locate_only) {
   if(liquid_probe)options.search->warn("Frex. В отдельных пробах давления при Tfr был конденсат. В точке замораживания подтверждено газовое состояние.");
   result.freeze_point=FreezeTemperaturePoint{std::move(chamber),std::move(low_state),flo};
   return result;
  }
  for(double p:pressures){
   if(p>=(*result.pressure_bracket_Pa)[1]) {
    options.append_pressure(p,[&] {
     auto e=evaluate(p);
     frozen_tfr_exit_temperature_guard_for_test(e.exit.tp_result.temperature_K,tfr);
     result.sections.push_back({std::move(e),{}});
    });
    continue;
   }
   if(p>(*result.pressure_bracket_Pa)[0]||p==pf)throw std::runtime_error("Exit pressure lies inside unresolved freeze-point bracket");
   auto q=r;q.chamber.temperature_K=tfr;q.chamber.pressure_Pa=pf;q.exit_pressure_Pa=p;
   options.append_pressure(p,[&] {
    auto f=solve_frozen_impl(q,data,true,chamber.properties.enthalpy_J,options,saturated ? &low_state : nullptr);
    std::map<std::string,double> expected,actual;for(const auto& x:low_state.amounts)expected.emplace(x.name,x.moles);for(const auto& x:f.chamber.amounts)actual.emplace(x.name,x.moles);
    if(expected.size()!=actual.size())throw std::runtime_error("Freeze point recomputation changed species");
    for(const auto& x:expected){auto it=actual.find(x.first);if(it==actual.end()||!frozen_throat_amounts_match_for_test(x.second,it->second))throw std::runtime_error("Freeze point recomputation changed composition");}
    const auto& original_props=low_state.properties;
    if(std::abs(f.chamber.properties.enthalpy_J-original_props.enthalpy_J)>1e-9*std::max(1.,std::abs(original_props.enthalpy_J)) ||
       std::abs(f.chamber.properties.entropy_J_per_K-original_props.entropy_J_per_K)>1e-9*std::max(1.,std::abs(original_props.entropy_J_per_K)))
     throw std::runtime_error("Freeze point recomputation changed properties");
    f.chamber=chamber;for(auto& warning:f.warnings){const std::string old="equilibrium throat";const auto where=warning.find(old);if(where!=std::string::npos)warning.replace(where,old.size(),"equilibrium freeze-temperature point");}
    if(!saturated)f.warnings.push_back("Freeze temperature was located by a finite TP entropy scan; continuity and global uniqueness are not established.");
    result.sections.push_back({{},std::move(f)});
   });
  }
  result.freeze_point=FreezeTemperaturePoint{std::move(chamber),std::move(low_state),flo};return result;
 }
 const double minimum=*std::min_element(pressures.begin(),pressures.end());
 constexpr unsigned n=24;
 const double lo=std::log(minimum),hi=std::log(p0);
 double a=0,b=0,fa=0;
 std::vector<double> probes;for(unsigned i=1;i<=n;++i)probes.push_back(hi+(lo-hi)*i/n);
 for(double p:pressures)probes.push_back(std::log(p));
 std::sort(probes.begin(),probes.end(),std::greater<double>());probes.erase(std::unique(probes.begin(),probes.end()),probes.end());
 std::map<double,NozzleResult> successful;
 auto scan=frozen_temperature_scan_for_test(hi,t0-tfr,probes,[&](double x){auto s=evaluate(std::exp(x));double f=s.exit.tp_result.temperature_K-tfr;successful.insert_or_assign(x,std::move(s));return f;});
 if(!scan){for(double p:pressures){auto e=evaluate(p);if(e.exit.tp_result.temperature_K<=tfr)throw std::runtime_error("Freeze-temperature crossing unresolved between probes");result.sections.push_back({std::move(e),{}});}result.warnings.push_back("Freeze temperature was not reached on sampled pressures; states between samples remain unverified.");return result;}
 a=(*scan)[0];b=(*scan)[1];auto best=std::optional<NozzleResult>(successful.at(a));fa=best->exit.tp_result.temperature_K-tfr;double besterr=std::abs(fa);
 const auto previous=successful.find(b);if(previous!=successful.end()&&std::abs(previous->second.exit.tp_result.temperature_K-tfr)<besterr){best=previous->second;besterr=std::abs(best->exit.tp_result.temperature_K-tfr);}
 for(unsigned i=0;i<36&&besterr>1e-7*std::max(1.0,tfr);++i){double x=(a+b)/2;auto v=evaluate(std::exp(x));double f=v.exit.tp_result.temperature_K-tfr;if((fa<0&&f<0)||(fa>0&&f>0)){a=x;fa=f;}else b=x;if(std::abs(f)<besterr){besterr=std::abs(f);best=std::move(v);}}
 if(besterr>1e-6*std::max(1.0,tfr))throw std::runtime_error("Freeze temperature residual not resolved");
 const double pf=best->exit.tp_result.pressure_Pa,h0=best->chamber.properties.enthalpy_J;
 result.pressure_bracket_Pa=std::array<double,2>{std::min(std::exp(a),pf),std::max(std::exp(b),pf)};
 for(size_t i=0;i<pressures.size();++i){double p=pressures[i];
  if(p==pf){result.sections.push_back({*best,{}});continue;}
  if(p>=(*result.pressure_bracket_Pa)[1]){auto e=evaluate(p);frozen_tfr_exit_temperature_guard_for_test(e.exit.tp_result.temperature_K,tfr);result.sections.push_back({std::move(e),{}});continue;}
  if(p>(*result.pressure_bracket_Pa)[0])throw std::runtime_error("Exit pressure lies inside unresolved freeze-point bracket");
  auto q=r;q.chamber.temperature_K=best->exit.tp_result.temperature_K;q.chamber.pressure_Pa=pf;q.exit_pressure_Pa=p;
  options.append_pressure(p,[&] {
   auto f=solve_frozen_impl(q,data,true,h0,options);
   std::map<std::string,double> expected,actual;for(const auto& x:best->exit.tp_result.amounts)expected.emplace(x.name,x.moles);for(const auto& x:f.chamber.amounts)actual.emplace(x.name,x.moles);
   if(expected.size()!=actual.size())throw std::runtime_error("Freeze point recomputation changed species");
   for(const auto& x:expected){auto it=actual.find(x.first);if(it==actual.end()||!frozen_throat_amounts_match_for_test(x.second,it->second))throw std::runtime_error("Freeze point recomputation changed composition");}
   if(std::abs(f.chamber.properties.entropy_J_per_K-best->exit.tp_result.properties.entropy_J_per_K)>1e-9*std::max(1.0,std::abs(best->exit.tp_result.properties.entropy_J_per_K))||std::abs(f.chamber.properties.enthalpy_J-best->exit.tp_result.properties.enthalpy_J)>1e-9*std::max(1.0,std::abs(best->exit.tp_result.properties.enthalpy_J)))throw std::runtime_error("Freeze point recomputation changed properties");
   f.chamber=best->chamber;
   for(auto& warning:f.warnings){const std::string old="equilibrium throat";const auto where=warning.find(old);if(where!=std::string::npos)warning.replace(where,old.size(),"equilibrium freeze-temperature point");}
   f.warnings.push_back("Freeze temperature was located by a finite pressure scan; continuity and global uniqueness are not established.");
   result.sections.push_back({{},std::move(f)});
  });
 }
 result.freeze_point=FreezeTemperaturePoint{std::move(best->chamber),std::move(best->exit.tp_result),best->exit.entropy_residual_J_per_K};return result;
}

}

FrozenTemperatureSections solve_nozzle_frozen_temperature(const NozzleRequest& original,double tfr,const std::vector<double>& pressures,const std::vector<Species>& data,FrozenFlowOptions options) {
 return temperature_sections(original,tfr,pressures,data,options,false);
}

bool frozen_throat_amounts_match_for_test(double a,double b) {
 if(!std::isfinite(a)||!std::isfinite(b)||a<0||b<0)return false;
 if(a==b)return true;
 if(a==0||b==0||std::fpclassify(a)==FP_SUBNORMAL||std::fpclassify(b)==FP_SUBNORMAL)return false;
 const double scale=std::max(std::abs(a),std::abs(b));
 return std::abs(a/scale-b/scale)<=1e-8;
}

bool select_frozen_cooling_phases(Request& inlet,const Result& chamber,const std::vector<Species>& data) {
 const double colder=std::nextafter(inlet.temperature_K,0.);
 std::set<std::string> absent;
 for(const auto& a:chamber.amounts) {
  if(inlet.budget)inlet.budget->checkpoint();
  if(!a.condensed || a.moles!=0 || a.trace)continue;
  const auto& row=find_species(data,a.name);
  if(thermo_interval_at(row,inlet.temperature_K) && !thermo_interval_at(row,colder))
   absent.insert(a.name);
 }
 if(absent.empty())return false;
 // Reproduce the full chamber state with the candidates on the cold
 // side. The original, unabridged result remains in the chamber report.
 auto q=inlet;
 auto& names=q.candidates;
 names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){return absent.count(name);}),names.end());
 const auto state=solve(q,data);
 const auto scale=verify_condensed_nozzle_equilibrium(state,q,data,inlet.budget);
 for(const auto& a:chamber.amounts) {
  if(absent.count(a.name))continue;
  const auto same=std::find_if(state.amounts.begin(),state.amounts.end(),[&](const auto& b){return a.name==b.name;});
  if(same==state.amounts.end() || same->trace!=a.trace || !frozen_throat_amounts_match_for_test(a.moles,same->moles))
   throw std::runtime_error("Frex. На границе таблиц изменился состав камеры.");
 }
 const auto& p=chamber.properties;
 if(std::abs(state.properties.enthalpy_J-p.enthalpy_J)>1e-9*std::max(1.,scale) ||
    std::abs(state.properties.entropy_J_per_K-p.entropy_J_per_K)>1e-9*std::max(1.,std::abs(p.entropy_J_per_K)))
  throw std::runtime_error("Frex. На границе таблиц изменились свойства камеры.");
 inlet=std::move(q);
 return true;
}

std::array<std::size_t,2> frozen_throat_bracket_for_test(const std::vector<std::optional<double>>& residuals) {
 auto first=std::find_if(residuals.begin(),residuals.end(),[](const auto& v){return bool(v);});
 if(first==residuals.end())throw std::runtime_error("Frozen area scan has no successful probes");
 const auto start=static_cast<std::size_t>(first-residuals.begin());
 for(std::size_t i=start;i<residuals.size();++i)if(!residuals[i]||!std::isfinite(*residuals[i]))throw std::runtime_error("Frozen area scan has internal failed probe");
 std::optional<std::array<std::size_t,2>> found;
 const auto record=[&](std::array<std::size_t,2> b){if(found)throw std::runtime_error("Frozen area scan has multiple brackets");found=b;};
 for(std::size_t i=start;i<residuals.size();++i) {
  const double a=*residuals[i];
  if(a==0)record({i,i});
  else if(i+1<residuals.size()) {const double b=*residuals[i+1];if((a<0&&b>0)||(a>0&&b<0))record({i,i+1});}
 }
 if(!found) {
  if(start!=0)throw std::runtime_error("Frozen area ratio unreachable after failed probes");
  throw NozzleAreaUnreachable("Frozen area ratio unreachable within scanned pressures");
 }
 return *found;
}

void frozen_tfr_equilibrium_guard_for_test(double pressure,double verified_low,double exit_temperature,double tfr) {
 if(!std::isfinite(pressure)||!std::isfinite(verified_low)||!std::isfinite(exit_temperature)||!std::isfinite(tfr)||pressure<=0||verified_low<=0||exit_temperature<=0||tfr<0)throw std::runtime_error("Invalid Tfr equilibrium guard input");
 if(pressure<verified_low*(1-32*std::numeric_limits<double>::epsilon()))throw std::runtime_error("Tfr pressure outside the verified trajectory range");
 if(exit_temperature<tfr)throw std::runtime_error("Tfr crossing outside the verified trajectory");
}
namespace {
// Equal endpoint amounts alone cannot exclude reactions in between.
// Once FIX is subtracted, independent free gas columns leave no degree
// of freedom anywhere along the verified gas path.
bool invariant_gas_path(const Request& q,const std::vector<Species>& data,const Result& chamber) {
 const auto names=detail::flow_products(q.candidates,q.fixed_species,data);
 if(q.ionized || names.empty() || chamber.amounts.size()!=names.size())return false;
 std::vector<const Species*> free_gases;
 for(const auto& name:names) {
  q.budget->checkpoint();
  const auto& row=find_species(data,name);
  if(row.condensed || row.charge || row.synthetic)return false;
  if(!detail::is_fixed_gas(q.fixed_species,name))free_gases.push_back(&row);
  if(std::none_of(chamber.amounts.begin(),chamber.amounts.end(),
     [&](const auto& a){return a.name==name && a.moles>0 && !a.trace;}))return false;
 }
 detail::verify_flow_fixed(q.fixed_species,chamber);
 return free_gases.empty() || detail::independent_neutral_species(free_gases,q.element_moles);
}

bool same_gas_amounts(const Result& chamber,const std::vector<Amount>& amounts) {
 if(chamber.amounts.size()!=amounts.size())return false;
 for(const auto& a:chamber.amounts) {
  const auto found=std::find_if(amounts.begin(),amounts.end(),[&](const auto& b){return b.name==a.name;});
  if(found==amounts.end() || found->trace || found->condensed || found->charge || found->solution_group ||
     !frozen_throat_amounts_match_for_test(a.moles,found->moles))return false;
 }
 return true;
}
} // namespace

FrozenTfrCriticalResult solve_nozzle_frozen_tfr_critical(const NozzleRequest& original,double tfr,const std::vector<FrozenThroatTarget>& targets,const std::vector<Species>& data,FrozenFlowOptions options) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(20));
 if(original.budget&&original.chamber.budget&&original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting Tfr critical budgets");
 auto r=original;r.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);r.chamber.budget=r.budget;
 r.budget->checkpoint();
 const double p0=r.chamber.pressure_Pa,t0=r.chamber.temperature_K;
 if(!std::isfinite(p0)||p0<=0||!std::isfinite(t0)||t0<=0||!std::isfinite(tfr)||tfr<0)throw std::runtime_error("Invalid Tfr critical request");
 for(const auto& t:targets)if(!std::isfinite(t.value)||t.value<=0||(t.kind!=FrozenThroatTargetKind::pressure_Pa&&t.kind!=FrozenThroatTargetKind::area_ratio)||(t.kind==FrozenThroatTargetKind::area_ratio&&t.value<1)||(t.kind==FrozenThroatTargetKind::pressure_Pa&&t.value>=p0))throw std::runtime_error("Invalid Tfr critical target");
 FrozenTfrCriticalResult out;
 if(tfr==0) {
  auto x=solve_nozzle_frozen_throat_sections(r,targets,data,options);
  out.reference_enthalpy_J=x.throat.state.exit.tp_result.properties.enthalpy_J;
  out.throat.equilibrium=std::move(x.throat.state);out.sound_speed_m_s=x.throat.sound_speed_m_s;out.search_pressure_bracket_Pa=x.throat.search_pressure_bracket_Pa;out.warnings=std::move(x.throat.warnings);
  out.sound_limits=x.throat.sound_limits;
  for(auto& s:x.sections) {
   if(s.frozen)out.sections.push_back({{},std::move(s.frozen),s.requested_area_ratio,s.actual_area_ratio,s.pressure_bracket_Pa,std::move(s.warnings)});
   else out.sections.push_back({out.throat.equilibrium,{},s.requested_area_ratio,s.actual_area_ratio,s.pressure_bracket_Pa,std::move(s.warnings)});
  }
  return out;
 }
 // On a gas path, sampling the low-temperature end unconditionally
 // can lose a verified warm solution (e.g. H2/O2). Try the original
 // interval once, sharing the budget and retaining internal failures.
 if(options.search && !options.condensed && options.automatic_bounds &&
    r.minimum_K==1000 && t0>1000 && tfr!=r.minimum_K) {
  auto standard=options;
  standard.automatic_bounds=false;
  try {
   auto warm=solve_nozzle_frozen_tfr_critical(r,tfr,targets,data,standard);
   if(!standard.area_gaps || std::none_of(standard.area_gaps->begin(),standard.area_gaps->end(),
      [](const auto& issue){return issue.temperature_limited;}))return warm;
   // A cold exit still needs the ordinary 300 K retry. Recompute the
   // shared throat and all targets in the same interval.
  }
  catch(const NozzleTemperatureLimit&){}
  catch(const NozzleThroatScanMiss&){}
  catch(const PSEntropyBelowRange&){}
  catch(const FrozenColdLimit&){}
  r.budget->checkpoint();
 }
 double low_ratio=.01,verified_low=.01*p0;
 if(options.condensed || options.search) {
  // For a known Tfr solve S(Tfr,P) = S0 once, down to the lowest
  // requested pressure. Do not require a fictitious exit there.
  const bool area=std::any_of(targets.begin(),targets.end(),[](auto t){
   return t.kind==FrozenThroatTargetKind::area_ratio && t.value>1;
  });
  if(area) {
   low_ratio=.001;
   if(options.search && !options.condensed)
    options.search->warn("Frex с Tfr. Давление выхода проверяется до 0,1% давления камеры.");
  }
  verified_low=low_ratio*p0;
  for(const auto& target:targets)if(target.kind==FrozenThroatTargetKind::pressure_Pa)
   verified_low=std::min(verified_low,target.value);
  tfr_temperature_bounds(r,options);
  if(tfr<t0) {
   auto probe=temperature_sections(r,tfr,{verified_low},data,options,true);
   out.freeze_point=std::move(probe.freeze_point);
   out.freeze_pressure_bracket_Pa=probe.pressure_bracket_Pa;
  }
 } else if(tfr<t0) {
  bool found=false;std::string last;
  for(double fraction:{.01,.02,.04,.08,.16,.25}) {
   try {auto probe=solve_nozzle_frozen_temperature(r,tfr,{fraction*p0},data);out.freeze_point=std::move(probe.freeze_point);out.freeze_pressure_bracket_Pa=probe.pressure_bracket_Pa;low_ratio=fraction;found=true;break;}
   catch(const CalculationCancelled&){throw;}catch(const std::runtime_error& e){last=e.what();}
  }
  if(!found)throw std::runtime_error("Tfr trajectory could not be established: "+last);
  verified_low=low_ratio*p0;
 }
 if(low_ratio>.01)out.warnings.push_back("Some low-pressure probes failed; the search range is reduced and failed probes are not physical boundaries.");
 if(!out.freeze_point && tfr<t0)out.warnings.push_back("Tfr was not reached on the verified pressure interval; the path outside it is not established.");
 const bool chamber_frozen=tfr==t0;
 auto eval=[&](double p)->FrozenTfrCriticalSection {
  r.budget->checkpoint();if(!std::isfinite(p)||p<=0||p>=p0)throw std::runtime_error("Invalid Tfr path pressure");
  if(chamber_frozen){auto q=r;q.exit_pressure_Pa=p;return {{},solve_nozzle_frozen_chamber(q,data,options),{},{},{},{}};}
  // A numeric pressure in a KP list follows the same equilibrium path
  // as a standalone PA. Avoid colder probes beyond the freeze point.
  const auto equilibrium_exit=[&] {
   auto q=r;q.exit_pressure_Pa=p;
   return equilibrium_to_tfr(q,tfr,data,options);
  };
  if(!out.freeze_point) {
   if(tfr<t0 && p<verified_low*(1-32*std::numeric_limits<double>::epsilon()))throw std::runtime_error("Tfr pressure outside the verified trajectory range");
   auto e=equilibrium_exit();
   if(tfr<t0)frozen_tfr_equilibrium_guard_for_test(p,verified_low,e.exit.tp_result.temperature_K,tfr);
   return {std::move(e),{},{},{},{},{}};
  }
  const auto& fp=*out.freeze_point;const double pf=fp.state.pressure_Pa;
  if(p==pf)return {equilibrium_exit(),{},{},{},{},{}};
  if(p>=(*out.freeze_pressure_bracket_Pa)[1]) {
   auto e=equilibrium_exit();
   if(e.exit.tp_result.temperature_K<tfr-1e-6*std::max(1.0,tfr))
    throw std::runtime_error("Additional Tfr crossing detected");
   return {std::move(e),{},{},{},{},{}};
  }
  if(p>(*out.freeze_pressure_bracket_Pa)[0])throw std::runtime_error("Pressure inside unresolved Tfr bracket");
  // Further expansion of a composition frozen at the lower temperature
  // limit cannot produce a state inside the allowed interval.
  if(p<pf && fp.state.temperature_K==r.minimum_K)
   throw FrozenColdLimit("Frex. Замораживание при Tfr на нижней границе температуры.");
  auto q=r;q.chamber.temperature_K=fp.state.temperature_K;q.chamber.pressure_Pa=pf;q.exit_pressure_Pa=p;
  auto f=solve_frozen_impl(q,data,true,fp.chamber.properties.enthalpy_J,options,
                           options.search && options.search->saturation.chamber ? &fp.state : nullptr);
  std::map<std::string,double> expected,actual;for(const auto& a:fp.state.amounts)expected.emplace(a.name,a.moles);for(const auto& a:f.chamber.amounts)actual.emplace(a.name,a.moles);
  if(expected.size()!=actual.size())throw std::runtime_error("Tfr recomputation changed species");
  for(const auto& a:expected){auto it=actual.find(a.first);if(it==actual.end()||!frozen_throat_amounts_match_for_test(a.second,it->second))throw std::runtime_error("Tfr recomputation changed composition");}
  if(std::abs(f.chamber.properties.enthalpy_J-fp.state.properties.enthalpy_J)>1e-9*std::max(1.0,std::abs(fp.state.properties.enthalpy_J))||std::abs(f.chamber.properties.entropy_J_per_K-fp.state.properties.entropy_J_per_K)>1e-9*std::max(1.0,std::abs(fp.state.properties.entropy_J_per_K)))throw std::runtime_error("Tfr recomputation changed properties");
  f.chamber=fp.chamber;for(auto& w:f.warnings){const std::string a="equilibrium throat";const auto i=w.find(a);if(i!=std::string::npos)w.replace(i,a.size(),"equilibrium freeze-temperature point");}
  return {{},std::move(f),{},{},{},{}};
 };
 auto flux=[](const FrozenTfrCriticalSection& s){return s.frozen?s.frozen->mass_flux_kg_m2_s:s.equilibrium->mass_flux_kg_m2_s;};
 auto equilibrium=original;
 equilibrium.budget=r.budget;equilibrium.chamber.budget=r.budget;
 // A different fit elsewhere in the search interval must not make
 // entropy rounding decide which side of the maximum contains Tfr.
 const bool invariant=!options.condensed && out.freeze_point &&
                      invariant_gas_path(r.chamber,data,out.freeze_point->chamber);
 if(invariant)equilibrium.refine_entropy=true;
 auto critical=frozen_throat(equilibrium,data,options);
 const double equilibrium_temperature=critical.state.exit.tp_result.temperature_K;
 const double reference_h=critical.state.exit.tp_result.properties.enthalpy_J;
 out.reference_enthalpy_J=reference_h;
 double pt=critical.state.exit.tp_result.pressure_Pa,jt=critical.state.mass_flux_kg_m2_s;
 out.search_pressure_bracket_Pa=critical.search_pressure_bracket_Pa;
 out.warnings.insert(out.warnings.end(),critical.warnings.begin(),critical.warnings.end());
 const bool near_throat=!chamber_frozen && tfr<t0 &&
                        std::abs(tfr-equilibrium_temperature)<=.002*equilibrium_temperature;
 if(near_throat) {
  const auto& inlet=critical.state.chamber;
  if(!invariant ||
     !same_gas_amounts(inlet,out.freeze_point->chamber.amounts) ||
     !same_gas_amounts(inlet,out.freeze_point->state.amounts) ||
     !same_gas_amounts(inlet,critical.state.exit.tp_result.amounts))
   throw std::runtime_error("Tfr too close to the estimated equilibrium throat temperature. Не подтверждено постоянство состава по всему пути.");
  out.warnings.push_back("Frex. Tfr вблизи горла. Балансы однозначно задают состав газа по всему пути. Сохранён проверенный максимум расхода.");
 }
 struct Sample{double x;std::optional<FrozenTfrCriticalSection> state;double f;};
 auto scan=[&](double low,double high,const auto& sample_at,bool throat) {
  std::vector<Sample> samples;
  constexpr unsigned count=32;
  bool cold=false,failed=false,reached=false;
  for(unsigned i=0;i<count;++i) {
   const double x=low+(high-low)*i/count;
   try {
    auto sample=sample_at(x);
    reached|=sample.f>=0;
    samples.push_back(std::move(sample));
    continue;
   } catch(const CalculationCancelled&){throw;}
     catch(const FrozenColdLimit&){cold=true;}
     catch(const PSEntropyBelowRange&){cold=true;}
     catch(const std::runtime_error&){failed=true;}
   if(!samples.empty() && samples.back().state)
    throw std::runtime_error(throat?"Tfr throat scan has internal failed probe":"Tfr area scan has internal failed probe");
   samples.push_back({x,{},0});
  }
  if((options.condensed || options.search) && cold && !reached && !failed && !refine_cold_edge(samples,high,sample_at)) {
   if(throat)throw NozzleThroatTemperatureLimit("Frex. Энтальпия горла не достигнута до нижней границы температуры.");
   throw NozzleAreaTemperatureLimit("Frex. Заданное отношение не достигнуто до нижней границы температуры.");
  }
  return samples;
 };
 if(!near_throat && !chamber_frozen && tfr<t0 && tfr>equilibrium_temperature) {
  if(!out.freeze_point)throw std::runtime_error("Tfr point not found before equilibrium throat");
  const double pf=out.freeze_point->state.pressure_Pa;
  const double high=std::log(pf), low=std::log(low_ratio*p0);
  if(!(low<high))throw std::runtime_error("No interval for frozen critical enthalpy");
  const auto sample_at=[&](double x) {
   auto s=eval(std::exp(x));
   if(!s.frozen)throw std::runtime_error("Freeze point not resolved");
   const double f=reference_h-s.frozen->exit.enthalpy_J;
   return Sample{x,std::move(s),f};
  };
  auto samples=scan(low,high,sample_at,true);
  samples.push_back({high,{},reference_h-out.freeze_point->state.properties.enthalpy_J});
  std::vector<std::optional<double>> residuals;for(size_t i=0;i<samples.size();++i)residuals.push_back(samples[i].state||i+1==samples.size()?std::optional<double>(samples[i].f):std::nullopt);
  const auto cross=frozen_throat_bracket_for_test(residuals);double l=samples[cross[0]].x,h=samples[cross[1]].x,fl=samples[cross[0]].f;auto best=*samples[cross[0]].state;double err=std::abs(fl);
  if(samples[cross[1]].state&&std::abs(samples[cross[1]].f)<err){best=*samples[cross[1]].state;err=std::abs(samples[cross[1]].f);}
  const double scale=std::max({1.0,std::abs(reference_h),std::abs(out.freeze_point->chamber.properties.enthalpy_J)});
  for(unsigned i=0;i<40&&err>1e-9*scale;++i) {
   auto sample=sample_at((l+h)/2);
   const double f=sample.f;
   if((fl>=0&&f>=0)||(fl<=0&&f<=0)){l=sample.x;fl=f;}else h=sample.x;
   if(std::abs(f)<err){err=std::abs(f);best=std::move(*sample.state);}
  }
  if(!best.frozen||err>1e-7*scale)throw std::runtime_error("Frozen critical enthalpy residual unresolved");
  pt=best.frozen->exit.pressure_Pa;jt=flux(best);out.throat=std::move(best);out.sound_speed_m_s.reset();out.search_pressure_bracket_Pa={std::min(std::exp(l),pt),std::max(std::exp(h),pt)};
  out.warnings.push_back("Frozen critical state uses the equilibrium critical enthalpy as an approximation inferred from ASTRA examples; exact ASTRA semantics are unknown. This state is not asserted sonic or a flow maximum.");
 } else {
  out.throat.equilibrium=std::move(critical.state);out.sound_speed_m_s=critical.sound_speed_m_s;
  out.sound_limits=critical.sound_limits;
  if(chamber_frozen)out.warnings.push_back("At Tfr equal to chamber temperature, the throat remains equilibrium while numeric exits freeze in the chamber, as observed in one ASTRA case.");
 }
 // Every requested area uses the same pressure grid and freeze point.
 // Keep only successful samples, never a failure or a cancelled state.
 std::map<double,FrozenTfrCriticalSection> area_samples;
 auto area_sample=[&](double p) {
  r.budget->checkpoint();
  const auto found=area_samples.find(p);
  if(found!=area_samples.end())return found->second;
  auto state=eval(p);
  if(targets.size()>1)area_samples.emplace(p,state);
  return state;
 };
 solve_nozzle_targets(targets,options.area_gaps,[&](const auto& target) {
  r.budget->checkpoint();
  if(target.kind==FrozenThroatTargetKind::pressure_Pa) {
   options.append_pressure(target.value,[&] {out.sections.push_back(eval(target.value));});
   return;
  }
  if(target.value==1){auto c=out.throat;c.requested_area_ratio=1;c.actual_area_ratio=1;c.pressure_bracket_Pa=std::array<double,2>{pt,pt};out.sections.push_back(std::move(c));return;}
  check_nozzle_area_resolution(target.value);
  const double xl=std::log(low_ratio),xh=std::log(pt/p0);
  const auto sample_at=[&](double z) {
   auto s=area_sample(p0*std::exp(z));
   const double f=jt/flux(s)/target.value-1;
   return Sample{z,std::move(s),f};
  };
  auto samples=scan(xl,xh,sample_at,false);
  if(chamber_frozen){auto s=eval(pt*(1-1e-7));const double f=jt/flux(s)/target.value-1;samples.push_back({std::log((pt*(1-1e-7))/p0),std::move(s),f});}
  else samples.push_back({xh,{},1/target.value-1});
  auto firstok=std::find_if(samples.begin(),samples.end()-1,[](const auto& s){return bool(s.state);});if(firstok==samples.end()-1)throw std::runtime_error("Tfr area scan has no successful probes");
  std::vector<std::optional<double>> residuals;for(size_t i=0;i<samples.size();++i)residuals.push_back(samples[i].state||(!chamber_frozen&&i+1==samples.size())?std::optional<double>(samples[i].f):std::nullopt);
  const auto cross=frozen_throat_bracket_for_test(residuals);double l=samples[cross[0]].x,h=samples[cross[1]].x,fl=samples[cross[0]].f;auto best=*samples[cross[0]].state;double err=std::abs(fl);
  if(samples[cross[1]].state&&std::abs(samples[cross[1]].f)<err){best=*samples[cross[1]].state;err=std::abs(samples[cross[1]].f);}
  for(unsigned i=0;i<32&&err>1e-7;++i){const double z=(l+h)/2;auto s=eval(p0*std::exp(z));const double f=jt/flux(s)/target.value-1;if((fl>=0&&f>=0)||(fl<=0&&f<=0)){l=z;fl=f;}else h=z;if(std::abs(f)<err){err=std::abs(f);best=std::move(s);}}
  const double actual=jt/flux(best);if(!std::isfinite(actual)||std::abs(actual/target.value-1)>2e-5)throw std::runtime_error("Tfr area residual unresolved");
  const double selected=best.frozen?best.frozen->exit.pressure_Pa:best.equilibrium->exit.tp_result.pressure_Pa;best.requested_area_ratio=target.value;best.actual_area_ratio=actual;best.pressure_bracket_Pa=std::array<double,2>{std::min(p0*std::exp(l),selected),std::max(p0*std::exp(h),selected)};
  best.warnings.push_back("Only sampled pressures were examined; continuity, global uniqueness and supersonic flow are not established.");if(firstok!=samples.begin())best.warnings.push_back("Lower-pressure probes failed and are not physical boundaries.");out.sections.push_back(std::move(best));
 });
 if(near_throat)for(const auto& section:out.sections) {
  r.budget->checkpoint();
  const auto& amounts=section.frozen ? section.frozen->exit.amounts : section.equilibrium->exit.tp_result.amounts;
  if(!same_gas_amounts(out.throat.equilibrium->chamber,amounts))
   throw std::runtime_error("Frex. При Tfr вблизи горла изменился состав на выходе.");
 }
 return out;
}

FrozenThroatSections solve_nozzle_frozen_throat_sections(const NozzleRequest& original,const std::vector<FrozenThroatTarget>& targets,
        const std::vector<Species>& data,FrozenFlowOptions options,const GasThroatCheck& check_gas) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(20));
 if(original.budget&&original.chamber.budget&&original.budget!=original.chamber.budget)throw std::runtime_error("Conflicting frozen throat budgets");
 auto r=original;r.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);r.chamber.budget=r.budget;
 for(const auto& t:targets)if(!std::isfinite(t.value)||t.value<=0||(t.kind!=FrozenThroatTargetKind::pressure_Pa&&t.kind!=FrozenThroatTargetKind::area_ratio)||(t.kind==FrozenThroatTargetKind::area_ratio&&t.value<1))throw std::runtime_error("Invalid frozen throat target");
 auto throat=frozen_throat(r,data,options);
 if(check_gas)check_gas(throat.state,throat.sound_speed_m_s.value());
 if(options.automatic_bounds && throat.state.exit.tp_result.temperature_K<=r.minimum_K)
  r.minimum_K=300;
 throat.warnings.push_back("The throat pressure is an approximate local estimate; distinguishability of pressures near it is not established.");
 const auto& eq=throat.state.exit.tp_result;const auto& chamber=throat.state.chamber;
 const double pt=eq.pressure_Pa,p0=r.chamber.pressure_Pa,jt=throat.state.mass_flux_kg_m2_s,h0=chamber.properties.enthalpy_J;
 if(!std::isfinite(pt)||pt<=.01*p0||pt>=p0||!std::isfinite(jt)||jt<=0||!std::isfinite(h0))throw std::runtime_error("Invalid frozen throat state");
 if(!std::isfinite(eq.properties.entropy_J_per_K)||!std::isfinite(chamber.properties.entropy_J_per_K)||std::abs(eq.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K)>2e-8*std::max({1.0,std::abs(eq.properties.entropy_J_per_K),std::abs(chamber.properties.entropy_J_per_K)}))throw std::runtime_error("Frozen throat entropy mismatch");
 // Check the independently computed equilibrium once before freezing.
 if(!targets.empty()) {
  auto q=r.chamber;
  q.temperature_K=eq.temperature_K;
  q.pressure_Pa=pt;
  auto repeat=q;
  if(options.search && options.search->saturation.chamber) {
   repeat.pressure_Pa=0;
   repeat.volume_m3=eq.properties.ideal_gas_volume_m3;
  }
  auto repeated=solve(repeat,data);
  if(repeat.volume_m3) {
   if(!std::isfinite(repeated.pressure_Pa) || std::abs(repeated.pressure_Pa/pt-1)>1e-10)
    throw std::runtime_error("Frex. При повторной проверке горла изменилось давление насыщения.");
   repeated.pressure_Pa=pt;
  }
  if(options.condensed)verify_condensed_nozzle_equilibrium(repeated,q,data,r.budget);
  else verify_nozzle_equilibrium(repeated,q,data,r.budget);
  std::map<std::string,double> expected,actual;
  for(const auto& a:eq.amounts)expected.emplace(a.name,a.moles);
  for(const auto& a:repeated.amounts)actual.emplace(a.name,a.moles);
  if(expected.size()!=actual.size())throw std::runtime_error("Frozen throat recomputation changed species");
  for(const auto& a:expected){auto it=actual.find(a.first);if(it==actual.end()||!frozen_throat_amounts_match_for_test(a.second,it->second))throw std::runtime_error("Frozen throat recomputation changed composition");}
  const double entropy_scale=std::max({1.0,std::abs(eq.properties.entropy_J_per_K),std::abs(repeated.properties.entropy_J_per_K)});
  if(std::abs(repeated.properties.entropy_J_per_K-eq.properties.entropy_J_per_K)>1e-9*entropy_scale||std::abs(repeated.properties.enthalpy_J-eq.properties.enthalpy_J)>1e-9*std::max({1.0,std::abs(eq.properties.enthalpy_J),std::abs(repeated.properties.enthalpy_J)}))throw std::runtime_error("Frozen throat recomputation changed properties");
 }
 auto evaluate=[&](double p,bool area_scan=false,bool expanded=false) {
  r.budget->checkpoint();
  if(!std::isfinite(p)||p<=0||p>=p0||std::abs(p/pt-1)<=1e-10)throw std::runtime_error("Frozen pressure is too close to throat or outside chamber pressure");
  NozzleRequest f=r;f.chamber.temperature_K=eq.temperature_K;f.chamber.pressure_Pa=pt;f.exit_pressure_Pa=p;
  if(expanded && options.automatic_bounds)f.minimum_K=300;
  auto out=area_scan ? solve_frozen_impl(f,data,true,h0,options,&eq)
                     : frozen_pressure(f,data,true,h0,options,&eq);
  const double delta=h0-out.exit.enthalpy_J;
  if(!std::isfinite(delta)||delta<=0)throw std::runtime_error("Frozen throat energy drop invalid");
  out.velocity_m_s=std::sqrt(2*delta/r.basis_kg);
  out.specific_area_m2_s_kg=out.exit.ideal_gas_volume_m3/r.basis_kg/out.velocity_m_s;
  out.mass_flux_kg_m2_s=1/out.specific_area_m2_s_kg;
  out.vacuum_velocity_m_s=out.velocity_m_s+p*out.specific_area_m2_s_kg;out.vacuum_isp_s=out.vacuum_velocity_m_s/9.80665;
  if(!std::isfinite(out.velocity_m_s)||out.velocity_m_s<=0||!std::isfinite(out.specific_area_m2_s_kg)||out.specific_area_m2_s_kg<=0||!std::isfinite(out.mass_flux_kg_m2_s)||!std::isfinite(out.vacuum_velocity_m_s)||!std::isfinite(out.vacuum_isp_s))throw std::runtime_error("Frozen throat flow properties invalid");
  out.chamber=chamber;
  out.warnings.push_back("Composition freezes at the equilibrium throat; velocity uses the total enthalpy drop from the original chamber. The throat pressure is an approximate local estimate; distinguishability of pressures near it, continuity and global uniqueness are not established.");
  return out;
 };
 std::vector<FrozenThroatSection> sections;sections.reserve(targets.size());
 solve_nozzle_targets(targets,options.area_gaps,[&](const auto& t) {
  r.budget->checkpoint();
  if(t.kind==FrozenThroatTargetKind::pressure_Pa) {
   options.append_pressure(t.value,[&] {sections.push_back({evaluate(t.value),{},{},{},{}});});
   return;
  }
  const double target=t.value;
  if(target==1) {sections.push_back({{},target,1.0,std::array<double,2>{pt,pt},{}});return;}
  check_nozzle_area_resolution(target);
  const double high=std::log(pt);
  struct Sample {double x;std::optional<FrozenNozzleResult> state;double f;};
  std::vector<Sample> samples;
  constexpr unsigned n=32;
  bool expanded=false;
  for(;;) {
   const double low=std::log((expanded?.001:.01)*p0);
   samples.clear();
   bool cold=false,failed=false,reached=false;
   for(unsigned i=0;i<n;++i) {
    const double x=low+(high-low)*i/n;
    try {
     auto s=evaluate(std::exp(x),true,expanded);
     const double f=jt/s.mass_flux_kg_m2_s/target-1;
     reached|=f>=0;
     samples.push_back({x,std::move(s),f});
     continue;
    } catch(const CalculationCancelled&){throw;}
      catch(const FrozenColdLimit&){cold=true;}
      catch(const std::runtime_error&){failed=true;}
    // An internal failure must never be bridged by a coarser retry.
    if(!samples.empty() && samples.back().state)throw std::runtime_error("Frozen area scan has internal failed probe");
    samples.push_back({x,{},0});
   }
   r.budget->checkpoint();
   if(reached || failed)break;
   // At the cold end the first successful pressure may already give
   // too small an area. Refine only a bracket limited by temperature.
   if(cold)reached=refine_cold_edge(samples,high,[&](double x) {
    auto s=evaluate(std::exp(x),true,expanded);
    const double f=jt/s.mass_flux_kg_m2_s/target-1;
    return Sample{x,std::move(s),f};
   });
   if((expanded || !options.automatic_bounds) && cold && !reached)
    throw NozzleAreaTemperatureLimit("Frex. Заданное отношение не достигнуто до нижней границы температуры.");
   if(reached || expanded || (!options.automatic_bounds && !options.search))break;
   // The pressure scan is independent of an explicit temperature floor.
   if(cold && !options.automatic_bounds)break;
   expanded=true;
  }
  samples.push_back({high,{},1/target-1}); // exact, verified equilibrium throat
  auto first=std::find_if(samples.begin(),samples.end()-1,[](const Sample& s){return bool(s.state);});
  if(first==samples.end()-1)throw std::runtime_error("Frozen area scan has no successful probes");
  for(auto it=first;it!=samples.end()-1;++it)if(!it->state)throw std::runtime_error("Frozen area scan has internal failed probe");
  std::vector<std::optional<double>> residuals;residuals.reserve(samples.size());
  for(std::size_t i=0;i<samples.size();++i)residuals.push_back(samples[i].state||i+1==samples.size()?std::optional<double>(samples[i].f):std::nullopt);
  const auto crossing=frozen_throat_bracket_for_test(residuals);
  double lo=samples[crossing[0]].x,hi=samples[crossing[1]].x, flo=samples[crossing[0]].f;
  auto best=*samples[crossing[0]].state;double err=std::abs(flo);
  if(samples[crossing[1]].state&&std::abs(samples[crossing[1]].f)<err){best=*samples[crossing[1]].state;err=std::abs(samples[crossing[1]].f);}
  for(unsigned i=0;i<32&&err>1e-7;++i){double mid=(lo+hi)/2;auto s=evaluate(std::exp(mid),true,expanded);double f=jt/s.mass_flux_kg_m2_s/target-1;if((flo>=0&&f>=0)||(flo<=0&&f<=0)){lo=mid;flo=f;}else hi=mid;if(std::abs(f)<err){err=std::abs(f);best=std::move(s);}}
  const double actual=jt/best.mass_flux_kg_m2_s,selected=best.exit.pressure_Pa;
  if(!std::isfinite(actual)||std::abs(actual/target-1)>2e-5)throw std::runtime_error("Frozen area residual not resolved");
  std::vector<std::string> warnings{"Only sampled pressures were examined; continuity, global uniqueness and supersonic flow are not established."};
  if(first!=samples.begin())warnings.push_back("Lower-pressure probes failed; failed probes are not physical boundaries.");
  best.expanded_bounds=expanded;
  sections.push_back({std::move(best),target,actual,std::array<double,2>{std::min(std::exp(lo),selected),std::max(std::exp(hi),selected)},std::move(warnings)});
 });
 return {std::move(throat),std::move(sections)};
}
}
