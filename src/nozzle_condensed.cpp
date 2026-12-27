#include "nozzle_condensed.hpp"
#include "nozzle_temperature.hpp"
#include "pure_ps.hpp"
#include "command.hpp"
#include "flow_fixed.hpp"
#include "ideal_equilibrium.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <set>
#include <stdexcept>
namespace ethermo {
namespace testing {
#ifdef ETHERMO_NOZZLE_CONDENSED_TESTING
thread_local std::function<void()> before_condensed_inverse;
void set_before_condensed_inverse(std::function<void()> f) { before_condensed_inverse=std::move(f); }
thread_local std::function<void()> after_condensed_local;
void set_after_condensed_local(std::function<void()> f) { after_condensed_local=std::move(f); }
#endif
}
double verify_condensed_nozzle_equilibrium(const Result& v,const Request& q,const std::vector<Species>& data,const CalculationBudget* budget) {
 auto check=[&]{if(budget)budget->checkpoint();};check();
 if(v.temperature_K!=q.temperature_K || v.pressure_Pa!=q.pressure_Pa || v.ionized!=q.ionized || v.ideal_solution_model ||
    !std::isfinite(v.max_kkt_residual)||v.max_kkt_residual<0||v.max_kkt_residual>1e-8)
    throw std::runtime_error("Invalid nozzle equilibrium state");
 const auto products=detail::flow_products(q.candidates,q.fixed_species,data);
 std::set<std::string> names(products.begin(),products.end()),seen;
 if(names.size()!=products.size())throw std::runtime_error("Duplicate nozzle candidate");
 detail::verify_flow_fixed(q.fixed_species,v);
 ElementVector atoms{};double gas=0,pos=0,neg=0,h=0,hs=0,s=0,ss=0;
 for(const auto& a:v.amounts) {
  check();const auto& sp=find_species(data,a.name);
  if(!names.count(a.name)||!seen.insert(a.name).second||a.condensed!=sp.condensed||a.charge!=sp.charge||a.solution_group||!std::isfinite(a.moles)||a.moles<0)
   throw std::runtime_error("Invalid nozzle species");
  if(a.condensed && sp.charge!=0)throw std::runtime_error("Charged condensed phases are unsupported");
  if(!a.condensed)gas+=a.moles;
  for(size_t e=0;e<element_count;++e)atoms[e]+=a.moles*sp.atoms[e];
  const double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
 }
 for(const auto& name:q.candidates){check();const auto& sp=find_species(data,name);bool compatible=true;for(size_t e=0;e<element_count;++e)if(sp.atoms[e]>0&&q.element_moles[e]==0)compatible=false;if(compatible&&!seen.count(name))throw std::runtime_error("Nozzle equilibrium omitted candidate");}
 if(!std::isfinite(gas)||gas<=0)throw std::runtime_error("Nozzle gas amount unavailable");
 for(size_t e=0;e<element_count;++e) {double b=q.element_moles[e];if(!std::isfinite(b)||b<0||!std::isfinite(atoms[e])||(b==0?atoms[e]!=0:std::abs(atoms[e]/b-1)>1e-9))throw std::runtime_error("Nozzle element balance failed");}
 if(q.ionized) {if(!std::isfinite(pos)||!std::isfinite(neg)||std::max(pos,neg)<=0||std::abs(pos-neg)>1e-9*std::max(pos,neg)||!std::isfinite(v.charge_residual_mol)||std::abs(v.charge_residual_mol-(pos-neg))>1e-9*std::max(pos,neg))throw std::runtime_error("Nozzle charge balance failed");}
 else if(pos!=0||neg!=0)throw std::runtime_error("Unexpected nozzle charge");
 for(const auto& a:v.amounts)if(a.moles>0) {
  check();const auto p=nasa_properties(find_species(data,a.name),q.temperature_K);
  const double hp=a.moles*p.h_J_mol;
  const double sp=a.moles*(p.s_J_mol_K-(a.condensed?0.0:gas_constant*(std::log(a.moles)-std::log(gas)+std::log(q.pressure_Pa)-std::log(standard_pressure))));
  if(!std::isfinite(hp)||!std::isfinite(sp))throw std::runtime_error("Nozzle properties not representable");h+=hp;hs+=std::abs(hp);s+=sp;ss+=std::abs(sp);
 }
 const double volume=gas*gas_constant*q.temperature_K/q.pressure_Pa;
 if(!std::isfinite(volume)||volume<=0||!std::isfinite(v.properties.ideal_gas_volume_m3)||std::abs(v.properties.ideal_gas_volume_m3/volume-1)>1e-9||
    !std::isfinite(h)||!std::isfinite(hs)||!std::isfinite(s)||!std::isfinite(ss)||!std::isfinite(v.properties.enthalpy_J)||!std::isfinite(v.properties.entropy_J_per_K)||
    std::abs(h-v.properties.enthalpy_J)>1e-9*std::max({1.0,hs,std::abs(h)})||std::abs(s-v.properties.entropy_J_per_K)>1e-9*std::max({1.0,ss,std::abs(s)}))
    throw std::runtime_error("Nozzle properties failed verification");
 return hs;
}

namespace {
std::set<std::string> active_phases(const Result& state) {
 std::set<std::string> phases;
 for(const auto& a:state.amounts)if(a.condensed && a.moles>0)phases.insert(a.name);
 return phases;
}

// A verified change between two states limits this section alone. Report
// the two observations without claiming an exact transition temperature.
NozzlePhaseLimit phase_change(const std::string& mode,const Result& hot,const Result& cold) {
 const auto describe=[](const Result& state) {
  std::string names;
  for(const auto& name:active_phases(state)) {
   if(!names.empty())names+=", ";
   names+=name;
  }
  std::ostringstream out;
  out<<std::setprecision(12)<<state.temperature_K<<" К ("<<(names.empty() ? "нет конденсата" : names)<<")";
  return out.str();
 };
 return NozzlePhaseLimit(mode+". На пути к сечению меняются активные фазы между "+
                         describe(hot)+" и "+describe(cold)+".");
}

// Each shared NASA endpoint belongs to the upper polynomial. A miss in
// one band is harmless, but never interpolate through a jump or a failure.
PSResult split_pa_exit(PSRequest q,const std::vector<Species>& data,
                       const std::vector<double>& joins,bool& alternate) {
 std::optional<PSResult> selected;
 const auto probe=[&](double upper) {
  q.budget->checkpoint();
  q.maximum_K=upper;
  const auto domain=upper==q.minimum_K ? InverseDomain::table_node : InverseDomain::interval;
  try {
   auto state=q.fixed_species.empty()?solve_pa_segment(q,data,domain,alternate):solve_fixed_nozzle_ps(q,data,domain);
   if(selected)throw NozzleTemperatureAmbiguity(q.pressure_Pa,selected->tp_result.temperature_K,
                                                state.tp_result.temperature_K);
   selected=std::move(state);
  } catch(const InverseRootNotBracketed&) {}
 };
 const double high=q.maximum_K;
 for(double t:joins) {
  if(t>high)break;
  probe(std::nextafter(t,q.minimum_K));
  q.minimum_K=t;
 }
 probe(high);
 if(!selected)throw InverseRootNotBracketed("PA. В заданных границах не найдено решение по энтропии.");
 return std::move(*selected);
}

// Follow the isentrope from the colder section back to the gas inlet.
// A condensate may vanish continuously in that direction. Replacing an
// active phase, or losing a finite amount at a fit limit, is not an onset.
template<class Evaluate>
void check_onset(const Result& cold,const Result& hot,const Evaluate& at_entropy,
                 std::vector<std::string>& warnings,const std::string& mode,int depth=0) {
 const auto liquid=active_phases(cold),vapor=active_phases(hot);
 if(liquid==vapor)return;
 if(!std::includes(liquid.begin(),liquid.end(),vapor.begin(),vapor.end()))
  throw NozzlePhaseLimit(mode+". На пути к выходу конденсат исчезает или сменяет фазу в интервале "+
                         std::to_string(cold.temperature_K)+"–"+std::to_string(hot.temperature_K)+" К.");
 if(hot.temperature_K-cold.temperature_K>1e-7*hot.temperature_K) {
  if(depth>=48)throw std::runtime_error(mode+". Не удалось локализовать начало конденсации.");
  std::optional<Result> mid;
  for(double fraction:{.5,.25,.75}) {
   const double t=cold.temperature_K+(hot.temperature_K-cold.temperature_K)*fraction;
   try {mid=at_entropy(t,cold.pressure_Pa,hot.pressure_Pa);break;}
   catch(const MXPhaseIndeterminate&) {}
   catch(const TPPhaseSearchError& e) {
    // At saturation the TP solver can be unable to choose a phase
    // even at an intermediate pressure. Keep both verified endpoints
    // and try the same off-centre temperatures as for the MX solver.
    if(e.kind!=TPPhaseSearchError::Kind::condensed_stability || fraction==.75)throw;
   }
  }
  if(!mid)throw MXPhaseIndeterminate();
  check_onset(cold,*mid,at_entropy,warnings,mode,depth+1);
  check_onset(*mid,hot,at_entropy,warnings,mode,depth+1);
  return;
 }
 double n=0,formed=0;
 std::string phases;
 for(const auto& row:cold.amounts) {
  n+=row.moles;
  if(row.condensed && row.moles>0 && !vapor.count(row.name)) {
   if(!phases.empty())phases+=", ";
   phases+=row.name;
   formed+=row.moles;
  }
 }
 const auto& a=cold.properties;
 const auto& b=hot.properties;
 const auto range=std::to_string(cold.temperature_K)+"–"+std::to_string(hot.temperature_K)+" К";
 if(!std::isfinite(n) || formed>1e-5*n ||
    std::abs(a.enthalpy_J-b.enthalpy_J)>1e-5*std::max(n*gas_constant*hot.temperature_K,std::abs(a.enthalpy_J)) ||
    std::abs(a.ideal_gas_volume_m3/b.ideal_gas_volume_m3-1)>1e-5)
  throw NozzlePhaseLimit(mode+". Не подтверждена непрерывность появления "+phases+" в интервале "+range+".");
 warnings.push_back(mode+". Проверено начало конденсации "+phases+" в интервале "+range+".");
}

// Probe the full equilibrium on the isentrope, including every condensed
// candidate. Sampling in T lets us check the exact join and both fits even
// when two adjacent pressure samples would skip the entire colder band.
std::optional<double> verify_pa_path(Request q,const Result& inlet,const Result& exit,const std::vector<Species>& data,
                                     const std::vector<double>& joins,const std::set<std::string>& active,
                                     std::vector<std::string>* section_warnings=nullptr,const char* mode="PA",double maximum_K=0,
                                     const NozzleSaturation* saturation=nullptr) {
 const double target=inlet.properties.entropy_J_per_K;
 double previous=exit.pressure_Pa;
 std::optional<double> join_error_J;
 const auto crosses=[&](const char* name) {
  return section_warnings && &data==&nasa_species() &&
      std::find(joins.begin(),joins.end(),1000.)!=joins.end() &&
      (std::find(q.candidates.begin(),q.candidates.end(),name)!=q.candidates.end() ||
       std::any_of(q.fixed_species.begin(),q.fixed_species.end(),[&](const auto& item){return item.first==name;}));
 };
 const bool sodium_join=crosses("Na2"),potassium_join=crosses("K2");
 const bool allow_onset=section_warnings && active.empty();
 const auto check=[&](const Result& state) {
  verify_condensed_nozzle_equilibrium(state,q,data,q.budget);
  if(!allow_onset && active_phases(state)!=active)
   throw phase_change(mode,inlet,state);
 };
 const auto check_below=[&](const Result& upper) {
  q.temperature_K=std::nextafter(upper.temperature_K,0.);
  q.pressure_Pa=upper.pressure_Pa;
  // Along saturation a polynomial change can shift the pressure too.
  // Compare both fits at the same gas volume and include the PV change.
  Result lower;
  if(saturation) {
   auto tv=q;
   tv.pressure_Pa=0;
   tv.volume_m3=upper.properties.ideal_gas_volume_m3;
   lower=solve(tv,data);
   q.pressure_Pa=lower.pressure_Pa;
  } else lower=solve(q,data);
  check(lower);
  if(allow_onset && active_phases(lower)!=active_phases(upper))
   throw NozzlePhaseLimit(std::string(mode)+". На стыке при "+std::to_string(upper.temperature_K)+" К меняются активные фазы.");
  const bool sodium=sodium_join && upper.temperature_K==1000;
  const bool potassium=potassium_join && upper.temperature_K==1000;
  if(!sodium && !potassium && (upper.temperature_K!=600 || &data!=&nasa_species() || !active_phases(upper).count("C(gr)")))return;
  // Bound the effect of the thermodynamic jump on the velocity estimate.
  const auto& a=upper.properties;
  const auto& b=lower.properties;
  double n=0;
  for(const auto& row:upper.amounts)n+=row.moles;
  const double dh=std::abs(a.enthalpy_J-b.enthalpy_J);
  const double ds=std::abs(a.entropy_J_per_K-b.entropy_J_per_K);
  const double thermal=n*gas_constant*upper.temperature_K;
  const double enthalpy=std::max(std::abs(a.enthalpy_J),std::abs(b.enthalpy_J));
  const double scale=sodium ? thermal+enthalpy : std::max(thermal,enthalpy);
  const std::string where=potassium ? (sodium ? "K2 и Na2 при 1000 К" : "K2 при 1000 К") :
                                  sodium ? "Na2 при 1000 К" : "C(gr) при 600 К";
  if(!std::isfinite(n) || !std::isfinite(dh) || !std::isfinite(ds) || !std::isfinite(scale) ||
     dh>(sodium ? 2e-8 : 1e-8)*scale ||
     ds>1e-8*std::max({n*gas_constant,std::abs(a.entropy_J_per_K),std::abs(b.entropy_J_per_K)}))
   throw NozzlePhaseLimit(std::string(mode)+". На стыке "+where+
                            " не подтверждена непрерывность энтальпии и энтропии смеси.");
  const double pv_error=saturation ? std::abs(upper.pressure_Pa-lower.pressure_Pa)*a.ideal_gas_volume_m3 : 0.;
  join_error_J=join_error_J.value_or(0.)+dh+std::max(maximum_K,inlet.temperature_K)*ds+pv_error;
  if(section_warnings) section_warnings->push_back(std::string(mode)+". По обе стороны стыка "+where+
                                           " проверены энтальпия и энтропия смеси.");
 };
 const auto at_entropy=[&](double t,double lo,double hi) {
  q.temperature_K=t;
  if(saturation) {
   auto state=saturation->at_temperature(q,t,data);
   q.pressure_Pa=state.pressure_Pa;
   if(!(q.pressure_Pa>lo && q.pressure_Pa<hi))
    throw NozzlePhaseLimit("На линии насыщения не подтверждено снижение давления.");
   check(state);
   return state;
  }
  for(int iteration=0;iteration<64;++iteration) {
   q.budget->checkpoint();
   q.pressure_Pa=lo+(hi-lo)/2;
   if(q.pressure_Pa==lo || q.pressure_Pa==hi)break;
   const auto state=solve(q,data);
   const double ds=state.properties.entropy_J_per_K-target;
   if(!std::isfinite(ds))break;
   if(std::abs(ds)<=1e-10*std::max(1.,std::abs(target))) {
    check(state);
    return state;
   }
   if(ds>0)lo=q.pressure_Pa;else hi=q.pressure_Pa;
  }
  throw std::runtime_error(std::string(mode)+". На пути от камеры до выхода не подтверждён баланс энтропии.");
 };
 std::optional<Result> colder;
 const auto continue_path=[&](const Result& state) {
  if(allow_onset)check_onset(colder ? *colder : exit,state,at_entropy,*section_warnings,mode);
 };
 const auto sample=[&](double t,bool join) {
  auto state=at_entropy(t,previous,inlet.pressure_Pa);
  continue_path(state);
  if(join)check_below(state);
  previous=state.pressure_Pa;
  if(allow_onset)colder=std::move(state);
 };
 double start=exit.temperature_K;
 const auto band=[&](double end) {
  for(int i=1;i<10;++i) {
   const double t=start+(end-start)*(i/10.);
   if(t>start && t<end)sample(t,false);
  }
 };
 for(double edge:joins)if(edge>start && edge<inlet.temperature_K) {
  band(edge);
  sample(edge,true);
  start=edge;
 }
 band(inlet.temperature_K);
 continue_path(inlet);
 // A chamber exactly at a join uses the upper fit. Its immediately
 // adjacent cooling state must also keep the same phases.
 const double below=std::nextafter(inlet.temperature_K,exit.temperature_K);
 if((sodium_join || potassium_join) && inlet.temperature_K==1000)check_below(inlet);
 else for(const auto& name:q.candidates) {
  q.budget->checkpoint();
  const auto& row=find_species(data,name);
  if(row.condensed && thermo_interval_at(row,inlet.temperature_K)!=thermo_interval_at(row,below)) {
   check_below(inlet);
   break;
  }
 }
 return join_error_J;
}

bool enthalpy_drop_resolved(double delta,const PSResult& exit,double maximum_K,
                         double chamber_hscale,double exit_hscale,std::optional<double> join_error_J) {
 // At fixed pressure dH = T dS along a smooth equilibrium branch. The P,S
 // stopping tolerance is scaled to total entropy, so it alone is insufficient
 // for a small enthalpy drop. Bound its effect using the bracket temperature,
 // an eightfold margin, and an additional floating-point roundoff allowance
 // on the absolute enthalpy contributions and entropy scale. Fail closed if
 // this estimate could exceed 1e-4 of the energy drop (~5e-5 in speed).
 // The bound is conditional on a smooth branch; continuity between probes
 // remains unverified and is explicitly reported in the result warnings.
 const double eps=std::numeric_limits<double>::epsilon();
 const double ds=std::abs(exit.entropy_residual_J_per_K)+128*eps*exit.entropy_scale_J_per_K;
 const double dh=8*maximum_K*ds+128*eps*(chamber_hscale+exit_hscale+std::abs(delta))+join_error_J.value_or(0.);
 return std::isfinite(ds) && std::isfinite(dh) && delta>0 && dh/delta<=1e-4;
}

void check_enthalpy_drop(double delta,const PSResult& exit,double maximum_K,
                         double chamber_hscale,double exit_hscale,std::optional<double> join_error_J) {
 if(!enthalpy_drop_resolved(delta,exit,maximum_K,chamber_hscale,exit_hscale,join_error_J))
  throw std::runtime_error("Nozzle enthalpy drop is too small for verified speed precision");
}
}

static bool pure_alkali_vapor(const Request& q,const std::vector<Species>& data) {
 return is_nasa_catalog(data) && q.fixed_species.empty() &&
        (q.element_moles[*element_index("Na")]>0 || q.element_moles[*element_index("K")]>0) &&
        std::count_if(q.element_moles.begin(),q.element_moles.end(),[](double x){return x>0;})==1;
}

std::optional<NozzlePhaseEdge> nozzle_phase_edge(Request warm,const Result& inlet,double edge,
                                     const std::vector<std::string>& candidates,const std::vector<Species>& data) {
 if(!warm.budget || !(edge>0 && edge<inlet.temperature_K))throw std::runtime_error("Invalid nozzle phase edge");
 const auto entropy=inlet.properties.entropy_J_per_K;
 // Use the full warm equilibrium, including any previous condensate. Holding
 // this pressure fixes the comparison even if the full equilibrium jumps.
 warm.temperature_K=edge;
 // The dry edge can supply the entropy for a pure vapor outlet
 // immediately below it. A small drop needs a tighter entropy bound.
 const double tolerance=pure_alkali_vapor(warm,data) ? 1e-14 : 1e-10;
 double low=0,high=inlet.pressure_Pa;
 for(int i=0;i<64;++i) {
  warm.budget->checkpoint();
  warm.pressure_Pa=low+(high-low)/2;
  if(warm.pressure_Pa==low || warm.pressure_Pa==high)break;
  const auto hot=solve(warm,data);
  const double ds=hot.properties.entropy_J_per_K-entropy;
  if(!std::isfinite(ds))break;
  if(std::abs(ds)>tolerance*std::max(1.,std::abs(entropy))) {
   if(ds>0)low=warm.pressure_Pa;else high=warm.pressure_Pa;
   continue;
  }
  verify_condensed_nozzle_equilibrium(hot,warm,data,warm.budget);
  warm.candidates=candidates;
  NozzlePhaseEdge out{solve(warm,data),candidates,{}};
  const auto& full=out.state;
  verify_condensed_nozzle_equilibrium(full,warm,data,warm.budget);
  for(const auto& item:full.amounts)if(item.condensed) {
   if(std::none_of(hot.amounts.begin(),hot.amounts.end(),[&](const auto& a){return a.name==item.name;})) {
    if(!out.phases.empty())out.phases+=", ";
    out.phases+=item.name;
    if(item.moles>0 || item.trace)out.new_phase_active=true;
   }
  }
  if(out.phases.empty())return {};
  if(!out.new_phase_active) {
   const auto& a=hot.properties;
   const auto& b=full.properties;
   const auto same=[](double x,double y){return std::abs(x-y)<=1e-9*std::max({1.,std::abs(x),std::abs(y)});};
   // G can be close to zero through cancellation of H and T*S. Use the
   // same energy scale as for its two terms in that case.
   const double scale=std::max({1.,std::abs(a.enthalpy_J),std::abs(b.enthalpy_J),
                                  std::abs(a.gibbs_energy_J),std::abs(b.gibbs_energy_J),
                                  edge*std::abs(a.entropy_J_per_K),edge*std::abs(b.entropy_J_per_K)});
   if(!same(a.enthalpy_J,b.enthalpy_J) || !same(a.entropy_J_per_K,b.entropy_J_per_K) ||
      !same(a.frozen_heat_capacity_J_per_K,b.frozen_heat_capacity_J_per_K) ||
      !std::isfinite(scale) || !(std::abs(a.gibbs_energy_J-b.gibbs_energy_J)<=1e-9*scale) ||
      std::abs(a.ideal_gas_volume_m3/b.ideal_gas_volume_m3-1)>1e-9)return {};
   for(const auto& item:hot.amounts) {
    const auto match=std::find_if(full.amounts.begin(),full.amounts.end(),[&](const auto& a){return a.name==item.name;});
    // A trace or a zero cannot silently stand in for an active phase.
    if(match==full.amounts.end() || match->trace!=item.trace ||
       std::abs(match->moles-item.moles)>1e-9*std::max(match->moles,item.moles))return {};
   }
   out.error_J=std::abs(a.enthalpy_J-b.enthalpy_J)+inlet.temperature_K*std::abs(a.entropy_J_per_K-b.entropy_J_per_K);
  }
  return out;
 }
 return {};
}

// Above the liquid table there is only gas. A checked, dry edge can
// act as the inlet of the colder isentrope, without adding the liquid
// to the actual high-temperature chamber.
static const NozzlePhaseEdge* vapor_edge(const FrozenSearch& path,const Request& q,
                                        const std::vector<Species>& data) {
 if(!path.allow_condensation || path.cooling_edges.size()!=1 || !pure_alkali_vapor(q,data))return nullptr;
 const auto& edge=path.cooling_edges.front();
 if(edge.new_phase_active || (edge.phases!="Na(L)" && edge.phases!="K(L)"))
  return nullptr;
 return &edge;
}

// The normal P,S tolerance can consume the whole velocity error
// allowance for a small pressure drop. Stay within the selected gas
// interval and accept a correction only if equilibrium stays dry.
static void refine_vapor_exit(Request& q,PSResult& exit,const std::vector<Species>& data) {
 const auto& bounds=exit.temperature_bracket_K;
 const auto dry=[](const Result& state) {
  return std::none_of(state.amounts.begin(),state.amounts.end(),
                      [](const auto& a){return a.condensed && (a.moles!=0 || a.trace);});
 };
 if(!dry(exit.tp_result))return;
 for(unsigned step=0;step<4;++step) {
  q.budget->checkpoint();
  const double ds=exit.entropy_residual_J_per_K;
  const double cp=exit.tp_result.properties.frozen_heat_capacity_J_per_K;
  if(std::abs(ds)<=1e-14*exit.entropy_scale_J_per_K || !(cp>0))break;
  // Frozen Cp is a slope estimate only. Recompute the full equilibrium.
  auto trial=q;
  trial.temperature_K=q.temperature_K-ds*q.temperature_K/cp;
  if(!(trial.temperature_K>=bounds[0] && trial.temperature_K<=bounds[1]) ||
     trial.temperature_K==q.temperature_K)break;
  auto state=solve(trial,data);
  if(!dry(state))break;
  // Recheck the corrected state with the full set of candidates by V,T.
  auto tv=trial;
  tv.volume_m3=state.properties.ideal_gas_volume_m3;
  tv.pressure_Pa=0;
  state=solve(tv,data);
  if(!(std::abs(state.pressure_Pa/q.pressure_Pa-1)<=1e-10))break;
  state.pressure_Pa=q.pressure_Pa;
  const double residual=state.properties.entropy_J_per_K-exit.target_entropy_J_per_K;
  if(!(std::abs(residual)<std::abs(ds)) || !dry(state))break;
  exit.tp_result=std::move(state);
  exit.entropy_residual_J_per_K=residual;
  ++exit.iterations;
  q.temperature_K=trial.temperature_K;
 }
}

void verify_condensed_section_path(Request inlet,NozzleResult& result,const std::vector<Species>& data,const char* mode,
                                    const FrozenSearch& search) {
 if(!inlet.budget)throw std::runtime_error("Missing condensed nozzle path budget");
 inlet.budget->checkpoint();
 const auto& chamber=result.chamber;
 const auto& exit=result.exit.tp_result;
 const auto active=active_phases(chamber);
 if(!active.empty() && active!=active_phases(exit))
  throw phase_change(mode,chamber,exit);
 // The search can sample colder fits. Require continuous data and
 // verified equilibria on the path actually traversed by this section.
 const auto leg=[&](const Result& from,const Result& to) {
  PSRequest path{to.pressure_Pa,from.properties.entropy_J_per_K,to.temperature_K,from.temperature_K,
                 inlet.element_moles,detail::flow_products(inlet.candidates,inlet.fixed_species,data),inlet.ionized};
  path.budget=inlet.budget;
  const auto joins=preflight_pa_path(path,data,true);
  auto saturation=search.saturation;
  if(const auto* edge=vapor_edge(search,inlet,data);edge && &from==&edge->state)
   saturation.chamber=&from;
  return verify_pa_path(inlet,from,to,data,joins,active,&result.warnings,mode,chamber.temperature_K,
                        saturation.chamber ? &saturation : nullptr);
 };
 const auto hs=verify_condensed_nozzle_equilibrium(chamber,inlet,data,inlet.budget);
 std::optional<double> error;
 const Result* from=&chamber;
 for(const auto& edge:search.cooling_edges) {
  const auto& at=edge.state;
  if(exit.temperature_K>at.temperature_K)break;
  if(edge.new_phase_active)
   throw NozzlePhaseLimit(std::string(mode)+". Не подтверждено нулевое количество конденсата на границе таблицы.");
  if(!active.empty() && active_phases(at)!=active)
   throw NozzlePhaseLimit(std::string(mode)+". На границе таблицы изменились активные фазы.");
  if(at.pressure_Pa>=from->pressure_Pa || (exit.temperature_K<at.temperature_K && exit.pressure_Pa>=at.pressure_Pa))
   throw NozzlePhaseLimit(std::string(mode)+". Не подтверждено снижение давления на границе таблицы.");
  error=error.value_or(0.)+leg(*from,at).value_or(0.)+edge.error_J;
  inlet.candidates=edge.candidates;
  from=&at;
 }
 if(from->temperature_K>exit.temperature_K) {
  if(const auto last=leg(*from,exit))error=error.value_or(0.)+*last;
 } else if(active_phases(exit)!=active_phases(*from))
  throw NozzlePhaseLimit(std::string(mode)+". На границе таблицы изменились активные фазы.");
 if(error) {
  inlet.temperature_K=exit.temperature_K;
  inlet.pressure_Pa=exit.pressure_Pa;
  const auto es=verify_condensed_nozzle_equilibrium(exit,inlet,data,inlet.budget);
  check_enthalpy_drop(chamber.properties.enthalpy_J-exit.properties.enthalpy_J,
                      result.exit,chamber.temperature_K,hs,es,error);
 }
}

void verify_nosol_nozzle_path(const Request& inlet,const NozzleResult& result,const std::vector<Species>& data) {
 if(!inlet.budget)throw std::runtime_error("NoSol path verification requires the nozzle budget");
 inlet.budget->checkpoint();
 verify_pa_path(inlet,result.chamber,result.exit.tp_result,data,{},active_phases(result.chamber));
}
NozzleResult solve_nozzle_pure_condensed(const NozzleRequest& r,const std::vector<Species>& data,FrozenSearch* segments) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 const auto* budget=r.budget?r.budget:(r.chamber.budget?r.chamber.budget:&local);budget->checkpoint();
 if(r.budget&&r.chamber.budget&&r.chamber.budget!=r.budget)throw std::runtime_error("Conflicting nozzle budgets");
 if(r.chamber.volume_m3)throw std::runtime_error("Nozzle requires TP");
 if(!std::isfinite(r.basis_kg)||r.basis_kg<=0||!std::isfinite(r.exit_pressure_Pa)||r.exit_pressure_Pa<=0||!std::isfinite(r.chamber.pressure_Pa)||r.exit_pressure_Pa>=r.chamber.pressure_Pa||
    !std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||r.maximum_K<r.chamber.temperature_K||r.minimum_K>=r.chamber.temperature_K)
  throw std::runtime_error("Invalid nozzle pressure, temperature interval, or mass basis");
 auto mass=element_basis_kg(r.chamber.element_moles);
 if(!mass || std::abs(*mass/r.basis_kg-1)>1e-9)throw std::runtime_error("Nozzle basis does not match elemental mass");
 auto q=r.chamber;q.budget=budget;
 auto chamber=segments ? segments->inlet_state(q,data) : solve(q,data);
 const double chamber_hscale=verify_condensed_nozzle_equilibrium(chamber,q,data,budget);
 PSRequest search{r.exit_pressure_Pa,chamber.properties.entropy_J_per_K,r.minimum_K,r.maximum_K,q.element_moles,q.candidates,q.ionized};search.budget=budget;
 search.fixed_species=q.fixed_species;
 const bool pa=r.exit_maximum_K && r.allow_local_ps_fallback && !segments;
 std::vector<double> joins;
 bool alternate=false;
 if(pa) {
  if(!std::isfinite(*r.exit_maximum_K) || *r.exit_maximum_K<=r.minimum_K || *r.exit_maximum_K>q.temperature_K)
   throw std::runtime_error("Invalid condensed nozzle exit bounds");
  search.maximum_K=q.temperature_K;
  // Coverage and phase checks include the fixed gas. Keep its amount
  // separate when solving the constrained equilibrium below.
  auto coverage=search;
  coverage.candidates=detail::flow_products(search.candidates,search.fixed_species,data);
  coverage.fixed_species.clear();
  joins=preflight_pa_path(coverage,data);
  search.maximum_K=*r.exit_maximum_K;
  search.refine_entropy=true;
 }
 PSResult exit;
 std::optional<NozzlePurePSLocalTrace> local_trace;
 try {
#ifdef ETHERMO_NOZZLE_CONDENSED_TESTING
 if(testing::before_condensed_inverse)testing::before_condensed_inverse();
#endif
 if(!joins.empty() && joins.front()<=search.maximum_K)exit=split_pa_exit(search,data,joins,alternate);
 else if(segments) {
  // For a known inlet, a manual interval can narrow the pressure
  // outlet only. Check the full path to the chamber after selection.
  if(r.exit_maximum_K) {
   if(!std::isfinite(*r.exit_maximum_K) || *r.exit_maximum_K<=search.minimum_K ||
      *r.exit_maximum_K>q.temperature_K)throw std::runtime_error("Invalid condensed nozzle exit bounds");
   search.maximum_K=*r.exit_maximum_K;
  }
  if(const auto* edge=vapor_edge(*segments,q,data);edge && search.pressure_Pa<=edge->state.pressure_Pa) {
   const auto& start=edge->state;
   search.candidates=edge->candidates;
   search.entropy_J_per_K=start.properties.entropy_J_per_K;
   search.maximum_K=std::min(search.maximum_K,start.temperature_K);
   if(search.maximum_K<search.minimum_K)throw PSEntropyBelowRange("Сопло. Выход ниже границы поиска.");
   exit=NozzleSaturation{&start}.at_pressure(search,data);
   exit.target_entropy_J_per_K=chamber.properties.entropy_J_per_K;
   exit.entropy_residual_J_per_K=exit.tp_result.properties.entropy_J_per_K-chamber.properties.entropy_J_per_K;
  } else exit=segments->saturation.chamber ? segments->saturation.at_pressure(search,data) : segments->equilibrium(search,data);
 }
 else if(search.fixed_species.empty())exit=solve_pure_ps(search,data);
 else {
  search.allow_condensed=true;
  search.refine_entropy=true;
  exit=solve_ps(search,data);
 }
 }
 catch(const TPSingularError& singular) {
  if(!r.allow_local_ps_fallback || !q.fixed_species.empty())throw;
  if(r.local_ps_trace){auto& t=*r.local_ps_trace;std::size_t i=0;const char* s=singular.what();for(;i+1<t.full_error.size() && s[i];++i){const unsigned char c=static_cast<unsigned char>(s[i]);t.full_error[i]=(c>=32&&c<127)?static_cast<char>(c):'?';}t.full_error[i]=0;if(s[i])++t.truncated_strings;}
  const bool retry_nosol=r.nosol_tp_retry && !q.ionized && !segments;
  // A small entropy error in a pressure probe shifts the apparent
  // maximum of the mass flux. Tighten before comparing throat probes.
  if(retry_nosol)search.refine_entropy=true;
  auto found=(pa || retry_nosol) ? solve_pa_local(search,data,r.local_ps_trace,alternate) :
                                   solve_pure_ps_local(search,data,r.local_ps_trace);
  if(retry_nosol && alternate)*r.nosol_tp_retry=true;
  local_trace=NozzlePurePSLocalTrace{found.requested_temperature_K,found.local_temperature_K,std::move(found.probes)};
  exit=std::move(found.result);
 }
 try {
#ifdef ETHERMO_NOZZLE_CONDENSED_TESTING
 if(local_trace && testing::after_condensed_local)testing::after_condensed_local();
#endif
 auto eq=q;eq.temperature_K=exit.tp_result.temperature_K;eq.pressure_Pa=r.exit_pressure_Pa;
 if(segments)if(const auto* edge=segments->edge_at(eq.temperature_K))eq.candidates=edge->candidates;
 double exit_hscale=verify_condensed_nozzle_equilibrium(exit.tp_result,eq,data,budget);
 if(segments && vapor_edge(*segments,q,data) && active_phases(exit.tp_result).empty() &&
    !enthalpy_drop_resolved(chamber.properties.enthalpy_J-exit.tp_result.properties.enthalpy_J,
                            exit,r.maximum_K,chamber_hscale,exit_hscale,{})) {
  refine_vapor_exit(eq,exit,data);
  exit_hscale=verify_condensed_nozzle_equilibrium(exit.tp_result,eq,data,budget);
 }
 const auto active_chamber=active_phases(chamber),active_exit=active_phases(exit.tp_result);
 if(active_chamber!=active_exit && !(segments && segments->allow_condensation && active_chamber.empty())) {
  if(segments)throw phase_change(segments->mode_label,chamber,exit.tp_result);
  throw std::runtime_error("Nozzle active condensed phases differ between chamber and exit");
 }
 chamber.gas_only_condensed_volume_ignored=!active_chamber.empty();
 exit.tp_result.gas_only_condensed_volume_ignored=!active_exit.empty();
 if(exit.tp_result.temperature_K>=chamber.temperature_K)throw std::runtime_error("Nozzle exit is not cooler than chamber");
 if(!std::isfinite(exit.entropy_residual_J_per_K)||!std::isfinite(exit.entropy_scale_J_per_K)||exit.entropy_scale_J_per_K<=0||std::abs(exit.entropy_residual_J_per_K)>2e-8*exit.entropy_scale_J_per_K)throw std::runtime_error("Nozzle entropy balance failed");
 std::optional<double> graphite_error_J;
 if(pa) {
  const auto t=exit.tp_result.temperature_K;
  if((t==search.minimum_K || t==search.maximum_K) &&
     std::abs(exit.entropy_residual_J_per_K)>64*std::numeric_limits<double>::epsilon()*exit.entropy_scale_J_per_K)
   throw std::runtime_error("PA. На границе диапазона выхода не подтверждён баланс энтропии.");
  graphite_error_J=verify_pa_path(q,chamber,exit.tp_result,data,joins,active_chamber);
 }
 const double delta=chamber.properties.enthalpy_J-exit.tp_result.properties.enthalpy_J;
 if(!std::isfinite(delta)||delta<=0)throw std::runtime_error("Nozzle enthalpy drop is not positive");
 check_enthalpy_drop(delta,exit,r.maximum_K,chamber_hscale,exit_hscale,graphite_error_J);
 const double velocity=std::sqrt(2*delta/r.basis_kg), volume=exit.tp_result.properties.ideal_gas_volume_m3/r.basis_kg;
 const double area=volume/velocity, flux=1/area, vacuum=velocity+r.exit_pressure_Pa*area, isp=vacuum/9.80665;
 if(!std::isfinite(velocity)||velocity<=0||!std::isfinite(volume)||volume<=0||!std::isfinite(area)||area<=0||!std::isfinite(flux)||flux<=0||!std::isfinite(vacuum)||!std::isfinite(isp)||std::abs(r.basis_kg*velocity*velocity/(2*delta)-1)>1e-12)throw std::runtime_error("Nozzle flow properties are not representable");
 NozzleResult out{std::move(chamber),std::move(exit),velocity,flux,area,vacuum,isp,{}};
 out.pure_ps_local=local_trace;
 if(graphite_error_J)out.warnings.push_back("PA. По обе стороны стыка C(gr) при 600 К проверены энтальпия и энтропия смеси.");
 if(alternate)out.warnings.push_back("PA. После singular равновесие повторно проверено обычным расчётом P,T на тех же веществах.");
 if(pa)out.warnings.push_back("PA. От камеры до выхода проверены активные фазы и баланс энтропии в отдельных точках. Между пробами равновесие не проверено.");
 if(out.pure_ps_local)out.warnings.push_back("P,S used a sampled local temperature bracket after a singular full-range solve; failed and unexamined probes are not physical boundaries, and other roots and stability between samples remain unverified.");
 out.warnings.push_back("Equilibrium pure-phase flow: condensed volume is approximated as zero and all phases share one velocity. KKT residual is reported by the equilibrium solvers, not independently reconstructed here. Phase stability and continuity between probes and global uniqueness are not established; equivalence to ASTRA is not established. Freezing is not modeled.");
 return out;
 } catch(const CalculationCancelled&) {throw;}
 catch(const std::runtime_error& e) {
  if(local_trace)std::throw_with_nested(NozzlePostLocalFailure(e.what(),std::move(*local_trace)));
  throw;
 }
}
}
