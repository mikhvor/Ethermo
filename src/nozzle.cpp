#include "nozzle.hpp"
#include "command.hpp"
#include "flow_fixed.hpp"
#include "fixed_charge_check.hpp"
#include "trace_probes.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
namespace ethermo {
NozzleTemperatureAmbiguity::NozzleTemperatureAmbiguity(double pressure_Pa,double low_K,double high_K)
 : std::runtime_error([&]{
  std::ostringstream message;
  message<<std::setprecision(14)<<"Сопло. При давлении "<<pressure_Pa
         <<" Па найдены две температуры "<<std::setprecision(17)<<low_K<<" и "<<high_K<<" К. Уточните диапазон температур.";
  return message.str();
 }()) {}
double verify_nozzle_equilibrium(const Result& v,const Request& q,const std::vector<Species>& data,const CalculationBudget* budget) {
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
  if(a.condensed && a.moles>0)throw std::runtime_error("Nozzle requires gas-only equilibrium; condensed volume is unavailable");
  if(!a.condensed)gas+=a.moles;
  for(size_t e=0;e<element_count;++e)atoms[e]+=a.moles*sp.atoms[e];
  const double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
 }
 for(const auto& name:q.candidates){check();const auto& sp=find_species(data,name);bool compatible=true;for(size_t e=0;e<element_count;++e)if(sp.atoms[e]>0&&q.element_moles[e]==0)compatible=false;if(compatible&&!seen.count(name))throw std::runtime_error("Nozzle equilibrium omitted candidate");}
 if(!std::isfinite(gas)||gas<=0)throw std::runtime_error("Nozzle gas amount unavailable");
 detail::verify_gas_traces(v,gas,q.allow_negligible_traces);
 for(size_t e=0;e<element_count;++e) {double b=q.element_moles[e];if(!std::isfinite(b)||b<0||!std::isfinite(atoms[e])||(b==0?atoms[e]!=0:std::abs(atoms[e]/b-1)>1e-9))throw std::runtime_error("Nozzle element balance failed");}
 if(q.ionized)detail::verify_ionized_charge(v,pos,neg,q.fixed_species,q.allow_negligible_traces,"Nozzle charge balance failed");
 else if(pos!=0||neg!=0)throw std::runtime_error("Unexpected nozzle charge");
 for(const auto& a:v.amounts)if(!a.condensed&&a.moles>0) {
  check();const auto p=nasa_properties(find_species(data,a.name),q.temperature_K);
  const double hp=a.moles*p.h_J_mol;
  const double sp=a.moles*(p.s_J_mol_K-gas_constant*(std::log(a.moles)-std::log(gas)+std::log(q.pressure_Pa)-std::log(standard_pressure)));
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
// At a polynomial join a small discontinuity in H or S can exceed the
// kinetic energy error budget for a weak expansion. Bound each contribution
// using the inventory, including the maximum charge available to electrons.
double nozzle_join_error(const Request& chamber,double exit_K,const std::vector<Species>& data){
 const auto mole_limit=[&](const Species& sp){
  double n=std::numeric_limits<double>::infinity();
  for(size_t e=0;e<element_count;++e)
   if(sp.atoms[e]>0)n=std::min(n,chamber.element_moles[e]/sp.atoms[e]);
  return n;
 };
 double error=0;
 for(const auto& name:detail::flow_products(chamber.candidates,chamber.fixed_species,data)){
  if(chamber.budget)chamber.budget->checkpoint();
  const auto& sp=find_species(data,name);
  if(sp.intervals.size()<2)continue;
  double per_mole=0;
  for(const auto& fit:sp.intervals){
   for(double t:{fit.minimum_K,fit.maximum_K}){
    if(!crosses_thermo_boundary(sp,t,exit_K,chamber.temperature_K))continue;
    if((t==exit_K && fit.maximum_K==t) || (t==chamber.temperature_K && fit.minimum_K==t))continue;
    if(thermo_interval_at(sp,t)==&fit)continue;
    Species side{};
    side.name=name;
    side.intervals={fit};
    const auto a=nasa_properties(sp,t),b=nasa_properties(side,t);
    per_mole+=std::abs(a.h_J_mol-b.h_J_mol)+t*std::abs(a.s_J_mol_K-b.s_J_mol_K);
   }
  }
  if(per_mole==0)continue;
  const auto fixed=std::find_if(chamber.fixed_species.begin(),chamber.fixed_species.end(),
                                [&](const auto& f){return f.first==name;});
  double n=fixed!=chamber.fixed_species.end()?fixed->second:mole_limit(sp);
  if(name=="e-" && sp.charge==-1){
   n=0;
   for(const auto& ion:chamber.candidates){
    const auto& positive=find_species(data,ion);
    if(positive.charge>0)n+=positive.charge*mole_limit(positive);
   }
  }
  error+=n*per_mole;
 }
 return error;
}

// Near the maximum mass flux, entropy rounding can dominate the change
// between adjacent pressure probes. Independent gases keep the same
// composition even when the NASA fit changes. The entropy solver still
// checks each fit boundary. Keep the single-polynomial restriction on
// private data, where arbitrary jumps are possible.
bool independent_gases(const Request& q,const std::vector<Species>& data,double minimum_K,double maximum_K){
 if(q.ionized)return false;
 std::array<bool,element_count> used{};
 for(const auto& name:q.candidates){
  if(q.budget)q.budget->checkpoint();
  const auto& row=find_species(data,name);
  if(row.condensed || row.charge || !row.astra_point_fits.empty() || row.astra_transition_fits)return false;
  const Interval* first=nullptr;
  for(const auto& fit:row.intervals){
   if(fit.minimum_K>maximum_K || fit.maximum_K<minimum_K)continue;
   if(first && &data!=&nasa_species() &&
      (fit.coefficients!=first->coefficients || fit.origin!=first->origin))return false;
   first=&fit;
  }
  if(!first)return false;
  for(size_t e=0;e<element_count;++e)if(row.atoms[e]>0){
   if(used[e])return false;
   used[e]=true;
  }
 }
 return true;
}
constexpr double nasa_join_K=6000.;
const double below_join_K=std::nextafter(nasa_join_K,0.);

NozzleResult solve_section(const NozzleRequest& r,const std::vector<Species>& data,const Request& q,
                           Result chamber,double chamber_hscale,PSRequest search);
}
bool nozzle_nasa_6000_join(const Request& chamber,const std::vector<Species>& data,
                          double minimum_K,double maximum_K) {
 if(&data!=&nasa_species() || chamber.temperature_K<nasa_join_K || minimum_K>nasa_join_K ||
    maximum_K<nasa_join_K)return false;
 bool split=false;
 for(const auto& name:detail::flow_products(chamber.candidates,chamber.fixed_species,data)) {
  if(chamber.budget)chamber.budget->checkpoint();
  const auto& row=find_species(data,name);
  if(row.condensed)return false;
  // Preserve the usual coverage checks everywhere except at this one
  // join. NASA selects the hotter polynomial at the boundary itself.
  try {
   if(minimum_K<nasa_join_K)validate_ps_species_intervals(row,minimum_K,below_join_K);
   validate_ps_species_intervals(row,nasa_join_K,maximum_K);
  } catch(const std::runtime_error&) {return false;}
  const auto* at=thermo_interval_at(row,nasa_join_K);
  if(at && at->minimum_K==nasa_join_K) {
   const auto* before=thermo_interval_at(row,below_join_K);
   if(!before || before->maximum_K!=nasa_join_K)return false;
   try {validate_ps_species_intervals(row,below_join_K,nasa_join_K);}
   catch(const std::runtime_error&) {split=true;}
  }
 }
 return split;
}
NozzleResult solve_nozzle(const NozzleRequest& r,const std::vector<Species>& data) {
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
 const auto* budget=r.budget?r.budget:(r.chamber.budget?r.chamber.budget:&local);budget->checkpoint();
 if(r.budget&&r.chamber.budget&&r.chamber.budget!=r.budget)throw std::runtime_error("Conflicting nozzle budgets");
 if(r.chamber.volume_m3)throw std::runtime_error("Nozzle requires TP");
 if(!std::isfinite(r.basis_kg)||r.basis_kg<=0||!std::isfinite(r.exit_pressure_Pa)||r.exit_pressure_Pa<=0||!std::isfinite(r.chamber.pressure_Pa)||r.exit_pressure_Pa>=r.chamber.pressure_Pa||
    !std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||r.maximum_K<r.chamber.temperature_K||r.minimum_K>=r.chamber.temperature_K)
  throw std::runtime_error("Invalid nozzle pressure, temperature interval, or mass basis");
 if(r.exit_maximum_K && (!std::isfinite(*r.exit_maximum_K) || *r.exit_maximum_K<r.minimum_K ||
                         *r.exit_maximum_K>r.maximum_K))
  throw std::runtime_error("PA. Доступный участок пути от камеры не пересекается с заданным диапазоном температуры выхода.");
 auto mass=element_basis_kg(r.chamber.element_moles);
 if(!mass || std::abs(*mass/r.basis_kg-1)>1e-9)throw std::runtime_error("Nozzle basis does not match elemental mass");
 auto q=r.chamber;q.budget=budget;auto chamber=solve(q,data);const double chamber_hscale=verify_nozzle_equilibrium(chamber,q,data,budget);
 PSRequest search{r.exit_pressure_Pa,chamber.properties.entropy_J_per_K,r.minimum_K,r.maximum_K,q.element_moles,q.candidates,q.ionized};search.budget=budget;
 search.fixed_species=q.fixed_species;
 search.allow_negligible_traces=q.allow_negligible_traces;
 // A suppressed reaction can be indistinguishable from an independent
 // gas in the chamber. Tighten the entropy tolerance as for that case.
 // The refined pressure grid near a cold boundary also needs a tight
 // entropy solve to distinguish neighbouring values of the mass flux.
 // Every probe still solves the full candidate set.
 search.refine_entropy=r.refine_entropy || !q.fixed_species.empty() || independent_gases(q,data,r.minimum_K,r.maximum_K) ||
     (q.allow_negligible_traces && std::any_of(chamber.amounts.begin(),chamber.amounts.end(),
                                               [](const auto& a){return a.trace;}));
 // A lower limit just above the join no longer intersects it, but it
 // can still exclude the hotter of two closely spaced solutions.
 if(r.exit_maximum_K || (&data==&nasa_species() && (r.split_nasa_6000 || r.minimum_K>=nasa_join_K))) {
  search.refine_entropy=true;
  search.strict_endpoints=true;
 }
 const bool split=r.split_nasa_6000 && nozzle_nasa_6000_join(q,data,r.minimum_K,r.maximum_K);
 if(r.exit_maximum_K) {
  // The outlet interval cannot mask a missing fit or a discontinuity
  // between its upper limit and the separately specified chamber.
  if(!split && *r.exit_maximum_K<q.temperature_K)for(const auto& name:detail::flow_products(q.candidates,q.fixed_species,data)) {
   budget->checkpoint();
   validate_ps_species_intervals(find_species(data,name),r.minimum_K,q.temperature_K);
  }
  search.maximum_K=*r.exit_maximum_K;
 }
 if(!split)
  return solve_section(r,data,q,std::move(chamber),chamber_hscale,search);

 // An explicit lower bound at the join selects only the hot side.
 if(search.minimum_K==nasa_join_K)
  return solve_section(r,data,q,std::move(chamber),chamber_hscale,search);

 // Test the two sides at the requested pressure. A jump down in entropy
 // can put the same target on both curves. Never interpolate across it.
 const auto entropy=[&](double temperature) {
  auto probe=q;
  probe.pressure_Pa=r.exit_pressure_Pa;
  probe.temperature_K=temperature;
  auto state=solve(probe,data);
  verify_nozzle_equilibrium(state,probe,data,budget);
  return state.properties.entropy_J_per_K;
 };
 const double target=search.entropy_J_per_K;
 const double cold_end=std::min(below_join_K,search.maximum_K);
 const double left=entropy(below_join_K),right=entropy(nasa_join_K);
 const double cold_top=cold_end==below_join_K ? left : entropy(cold_end);
 const bool cold=target<=cold_top;
 const bool hot=search.maximum_K>=nasa_join_K && q.temperature_K>nasa_join_K &&
                target>=right &&
                (search.maximum_K>=q.temperature_K || target<=entropy(search.maximum_K));
 if(!cold && !hot) {
  if(r.exit_maximum_K)throw std::runtime_error("PA. В заданном диапазоне температуры выхода решение не найдено.");
  throw std::runtime_error("Сопло. Заданная энтропия попала в разрыв таблиц NASA при 6000 К.");
 }
 std::optional<NozzleResult> upper;
 if(hot) {
  auto interval=search;
  interval.minimum_K=nasa_join_K;
  upper=solve_section(r,data,q,chamber,chamber_hscale,interval);
 }
 if(!cold)return std::move(*upper);
 search.maximum_K=cold_end;
 if(search.minimum_K==search.maximum_K && target<cold_top) {
  if(upper)return std::move(*upper);
  throw PSEntropyBelowRange("Сопло. Заданная энтропия ниже доступного диапазона.");
 }
 NozzleResult lower;
 try {
  lower=solve_section(r,data,q,std::move(chamber),chamber_hscale,search);
 } catch(const PSEntropyBelowRange&) {
  if(upper)return std::move(*upper);
  throw;
 }
 if(upper) {
  const auto a=lower.exit.tp_result.temperature_K,b=upper->exit.tp_result.temperature_K;
  throw NozzleTemperatureAmbiguity(r.exit_pressure_Pa,a,b);
 }
 lower.warnings.push_back("Сопло. По обе стороны стыка таблиц NASA при 6000 К энтропия проверена отдельно. Скачки энтальпии и энтропии учтены в оценке погрешности скорости.");
 return lower;
}
namespace {
NozzleResult solve_section(const NozzleRequest& r,const std::vector<Species>& data,const Request& q,
                           Result chamber,double chamber_hscale,PSRequest search) {
 const auto* budget=q.budget;
 PSResult exit;
 std::vector<std::string> search_warnings;
 double delta=0;
 for(;;){
  budget->checkpoint();
  // The user's lower limit can be the immediate predecessor of 6000 K.
  // In that case the cold interval contains one representable temperature.
  exit=search.minimum_K==search.maximum_K
       ? (search.fixed_species.empty()?solve_pure_ps_segment(search,data,InverseDomain::table_node)
                                      :solve_ps_segment(search,data,InverseDomain::table_node))
       : solve_ps(search,data);
  if(search.minimum_K==search.maximum_K && search.strict_endpoints &&
     std::abs(exit.entropy_residual_J_per_K)>64*std::numeric_limits<double>::epsilon()*exit.entropy_scale_J_per_K)
   throw std::runtime_error("PA. На границе диапазона выхода не подтверждён баланс энтропии.");
  // Keep probe diagnostics even if speed precision requires a second P,S search.
  if(search.allow_negligible_traces)for(const auto& warning:exit.warnings)
   if(std::find(search_warnings.begin(),search_warnings.end(),warning)==search_warnings.end())
    search_warnings.push_back(warning);
  auto eq=q;
  eq.temperature_K=exit.tp_result.temperature_K;
  eq.pressure_Pa=r.exit_pressure_Pa;
  const double exit_hscale=verify_nozzle_equilibrium(exit.tp_result,eq,data,budget);
  if(exit.tp_result.temperature_K>=chamber.temperature_K)throw std::runtime_error("Nozzle exit is not cooler than chamber");
  if(!std::isfinite(exit.entropy_residual_J_per_K)||!std::isfinite(exit.entropy_scale_J_per_K)||exit.entropy_scale_J_per_K<=0||std::abs(exit.entropy_residual_J_per_K)>2e-8*exit.entropy_scale_J_per_K)throw std::runtime_error("Nozzle entropy balance failed");
  delta=chamber.properties.enthalpy_J-exit.tp_result.properties.enthalpy_J;
  if(!std::isfinite(delta)||delta<=0)throw std::runtime_error("Nozzle enthalpy drop is not positive");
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
  const double dh=8*r.maximum_K*ds+128*eps*(chamber_hscale+exit_hscale+std::abs(delta))+
                  nozzle_join_error(q,exit.tp_result.temperature_K,data);
  if(std::isfinite(dh) && dh/delta<=1e-4)break;
  if(search.refine_entropy || !std::isfinite(dh))
   throw std::runtime_error("Nozzle enthalpy drop is too small for verified speed precision");
  // The endpoint near chamber pressure can need a tighter P,S root even
  // with a valid pressure drop. Retry once with the same physical checks.
  search.refine_entropy=true;
 }
 const double velocity=std::sqrt(2*delta/r.basis_kg), volume=exit.tp_result.properties.ideal_gas_volume_m3/r.basis_kg;
 const double area=volume/velocity, flux=1/area, vacuum=velocity+r.exit_pressure_Pa*area, isp=vacuum/9.80665;
 if(!std::isfinite(velocity)||velocity<=0||!std::isfinite(volume)||volume<=0||!std::isfinite(area)||area<=0||!std::isfinite(flux)||flux<=0||!std::isfinite(vacuum)||!std::isfinite(isp)||std::abs(r.basis_kg*velocity*velocity/(2*delta)-1)>1e-12)throw std::runtime_error("Nozzle flow properties are not representable");
 NozzleResult out{std::move(chamber),std::move(exit),velocity,flux,area,vacuum,isp,{}};
 out.warnings.push_back("Equilibrium gas-only flow at specified exit pressure; throat, condensed volume and freezing are not modeled. Stability between pressure samples and global uniqueness are not established.");
 if(search.allow_negligible_traces) {
  out.warnings.insert(out.warnings.end(),search_warnings.begin(),search_warnings.end());
  const auto warn=[&](const char* where,const Result& state) {
   const auto names=detail::trace_names(state);
   if(!names.empty())out.warnings.push_back(std::string(where)+" обнаружены следы "+names+
       ". Их вклад в балансы и свойства смеси пренебрежимо мал.");
  };
  warn("В камере",out.chamber);
  warn("В выходном сечении",out.exit.tp_result);
 }
 return out;
}
}
}
