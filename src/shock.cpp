#include "shock.hpp"
#include "command.hpp"
#include "fixed_charge_check.hpp"
#include "flow_fixed.hpp"
#include "trace_probes.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace ethermo {
namespace {
void checkpoint(const CalculationBudget* b){if(b)b->checkpoint();}
void validate_ranges(const Species& s,double lo,double hi) {
 if(s.synthetic||s.intervals.empty())throw std::runtime_error("Shock requires thermodynamic intervals: "+s.name);
 auto ranges=s.intervals;std::sort(ranges.begin(),ranges.end(),[](const Interval&a,const Interval&b){return a.minimum_K<b.minimum_K;});
 double covered=lo;
 for(size_t i=0;i<ranges.size();++i){const auto& r=ranges[i];
  if(!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||r.maximum_K<=r.minimum_K||std::any_of(r.coefficients.begin(),r.coefficients.end(),[](double x){return !std::isfinite(x);}))throw std::runtime_error("Invalid shock data: "+s.name);
  if(i && r.minimum_K<ranges[i-1].maximum_K && r.minimum_K<=hi && ranges[i-1].maximum_K>=lo)throw std::runtime_error("Overlapping shock data: "+s.name);
  if(i && r.minimum_K==ranges[i-1].maximum_K && crosses_thermo_boundary(s,r.minimum_K,lo,hi)){Species left=s,right=s;left.intervals={ranges[i-1]};right.intervals={r};auto a=nasa_properties(left,r.minimum_K),b=nasa_properties(right,r.minimum_K);double hs=std::max({gas_constant*r.minimum_K,std::abs(a.h_J_mol),std::abs(b.h_J_mol)}),ss=std::max({gas_constant,std::abs(a.s_J_mol_K),std::abs(b.s_J_mol_K)});if(!std::isfinite(hs)||!std::isfinite(ss)||std::abs(a.h_J_mol-b.h_J_mol)>1e-8*hs||std::abs(a.s_J_mol_K-b.s_J_mol_K)>1e-8*ss)throw ShockFitDiscontinuity("Discontinuous shock data: "+s.name);}
  if(covered>=hi||r.maximum_K<covered)continue;if(r.minimum_K>covered)throw std::runtime_error("Missing shock data: "+s.name);covered=std::max(covered,r.maximum_K);
 }
 if(covered<hi)throw std::runtime_error("Shock interval outside thermodynamic data: "+s.name);
}
}
ShockResult solve_shock_ps_with_evaluator(const ShockRequest& r,const std::vector<Species>& data,const std::function<Result(double)>& evaluator){
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));const auto* budget=r.budget?r.budget:&local;checkpoint(budget);
 if(!evaluator||!std::isfinite(r.initial_pressure_Pa)||r.initial_pressure_Pa<=0||!std::isfinite(r.final_pressure_Pa)||r.final_pressure_Pa<=r.initial_pressure_Pa||!std::isfinite(r.initial_volume_m3_kg)||r.initial_volume_m3_kg<=0||!std::isfinite(r.initial_enthalpy_J_kg)||!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||(r.check_boundary?r.maximum_K!=r.minimum_K:r.maximum_K<=r.minimum_K)||(r.candidates.empty() && r.fixed_species.empty()))throw std::runtime_error("Invalid shock input");
 auto mass=element_basis_kg(r.element_moles);if(!mass||std::abs(*mass-1)>1e-9)throw std::runtime_error("Shock requires element inventory on a 1 kg basis");
 std::set<std::string> names;
 for(const auto& name:detail::flow_products(r.candidates,r.fixed_species,data)){
  checkpoint(budget);
  if(!names.insert(name).second)throw std::runtime_error("Duplicate shock candidate");
  const auto& s=find_species(data,name);
  if(s.condensed && !r.allow_condensed)throw std::runtime_error("Shock requires a gas-only candidate set");
  if(s.condensed && s.charge)throw std::runtime_error("Charged condensates are unsupported in shock equilibrium");
  if(s.charge && !r.ionized)throw std::runtime_error("Charged candidate requires ionization");
  validate_ranges(s,r.minimum_K,r.maximum_K);
 }
 const double u1=r.initial_enthalpy_J_kg-r.initial_pressure_Pa*r.initial_volume_m3_kg;
 if(!std::isfinite(u1))throw std::runtime_error("Invalid initial internal energy");
 struct Probe{Result result;double u,f,scale,jump_scale;};
 bool used_condensate_only_probe=false;
 auto probe=[&](double t){checkpoint(budget);auto v=[&](){try{auto value=evaluator(t);checkpoint(budget);return value;}catch(const CalculationCancelled&){throw;}catch(...){checkpoint(budget);throw;}}();
  if(v.temperature_K!=t||v.pressure_Pa!=r.final_pressure_Pa||v.ionized!=r.ionized||!std::isfinite(v.max_kkt_residual)||v.max_kkt_residual<0||v.max_kkt_residual>1e-8)throw std::runtime_error("Invalid shock equilibrium");
  detail::verify_flow_fixed(r.fixed_species,v);
  double gas=0,pos=0,neg=0;
  bool condensate=false;
  ElementVector atoms{};
  std::set<std::string> seen;
  for(const auto& a:v.amounts){
   checkpoint(budget);
   const auto& s=find_species(data,a.name);
   if(!seen.insert(a.name).second || !names.count(a.name) || a.condensed!=s.condensed ||
      a.solution_group || a.charge!=s.charge || !std::isfinite(a.moles) || a.moles<0)
    throw std::runtime_error("Invalid shock species");
   if(s.condensed)condensate=condensate || a.moles>0;
   else gas+=a.moles;
   for(size_t k=0;k<element_count;++k)atoms[k]+=a.moles*s.atoms[k];
   const double charge=a.moles*a.charge;
   if(charge>0)pos+=charge;else neg-=charge;
  }
  for(const auto& name:r.candidates){const auto& s=find_species(data,name);bool compatible=true;for(size_t k=0;k<element_count;++k)if(s.atoms[k]>0&&r.element_moles[k]==0)compatible=false;if(compatible&&!seen.count(name))throw std::runtime_error("Shock equilibrium omitted candidate");}
  for(size_t k=0;k<element_count;++k){const auto b=r.element_moles[k];if(!std::isfinite(b)||b<0||!std::isfinite(atoms[k])||(b==0?atoms[k]!=0:std::abs(atoms[k]/b-1)>1e-9))throw std::runtime_error("Shock element balance failed");}
  detail::verify_gas_traces(v,gas,r.allow_negligible_traces);
  if(r.ionized)detail::verify_ionized_charge(v,pos,neg,{},r.allow_negligible_traces,"Shock charge balance failed");
  else if(pos!=0||neg!=0)throw std::runtime_error("Unexpected shock charge");
  const double vol=gas*gas_constant*t/r.final_pressure_Pa;
  // A condensed-only endpoint can bound the energy root. It cannot
  // supply the downstream gas state used in the jump conditions.
  if(r.allow_condensed && condensate && gas==0 && v.properties.ideal_gas_volume_m3==0) {
   used_condensate_only_probe=true;
  } else if(!std::isfinite(vol) || vol<=0 || !std::isfinite(v.properties.ideal_gas_volume_m3) ||
            std::abs(v.properties.ideal_gas_volume_m3/vol-1)>1e-9) {
   throw std::runtime_error("Shock EOS verification failed");
  }
  double h=0,s=0,hs=0,ss=0;
  for(const auto& a:v.amounts)if(a.moles>0){
   checkpoint(budget);
   const auto p=nasa_properties(find_species(data,a.name),t);
   const double dh=a.moles*p.h_J_mol;
   // Pure condensed phases have unit activity. Only gases contribute
   // partial pressures and the associated entropy of mixing.
   double entropy=p.s_J_mol_K;
   if(!a.condensed)
    entropy-=gas_constant*(std::log(a.moles)-std::log(gas)+std::log(r.final_pressure_Pa)-std::log(standard_pressure));
   const double ds=a.moles*entropy;
   h+=dh;s+=ds;hs+=std::abs(dh);ss+=std::abs(ds);
  }
  if(!std::isfinite(h)||!std::isfinite(s)||!std::isfinite(hs)||!std::isfinite(ss)||!std::isfinite(v.properties.enthalpy_J)||!std::isfinite(v.properties.entropy_J_per_K)||std::abs(h-v.properties.enthalpy_J)>1e-9*std::max(1.,hs)||std::abs(s-v.properties.entropy_J_per_K)>1e-9*std::max(1.,ss))throw std::runtime_error("Shock H/S verification failed");
  const double u=h-r.final_pressure_Pa*vol;
  const double work=.5*(r.initial_pressure_Pa+r.final_pressure_Pa)*(r.initial_volume_m3_kg-vol);
  const double f=u-u1-work;
  const double scale=std::max({1.,std::abs(u),std::abs(u1),std::abs(work),hs});
  const double jump_scale=std::max(std::abs(u-u1),std::abs(work));
  if(!std::isfinite(u)||!std::isfinite(f)||!std::isfinite(scale)||!std::isfinite(jump_scale))
   throw std::runtime_error("Shock energy is not representable");
  if(r.trace_probes && r.allow_negligible_traces)r.trace_probes->observe(v);
  v.properties.ideal_gas_volume_m3=vol;
  v.gas_only_condensed_volume_ignored=condensate;
  return Probe{std::move(v),u,f,scale,jump_scale};
 };
 double lo=r.minimum_K,hi=r.maximum_K;
 constexpr double tol=1e-10;
 auto finish=[&](Probe p,unsigned it){
  const double v=p.result.properties.ideal_gas_volume_m3;
  if(!(v>0))throw std::runtime_error("Shock final state requires a gas phase");
  ShockResult out;
  if(v>r.initial_volume_m3_kg) {
   if(!r.allow_expansion_state)throw ShockExpansion("Shock compression branch required");
   out.expansion=true;
   out.particle_velocity_jump_m_s=out.shock_speed_m_s=std::numeric_limits<double>::quiet_NaN();
  } else {
   const double dv=r.initial_volume_m3_kg-v,dp=r.final_pressure_Pa-r.initial_pressure_Pa;
   if(!(dv>0))throw std::runtime_error("Shock compression branch required");
   const double flux=std::sqrt(dp/dv);
   if(!std::isfinite(flux)||flux<=0)throw std::runtime_error("Shock velocity unrepresentable");
   out.particle_velocity_jump_m_s=flux*dv;
   out.shock_speed_m_s=flux*r.initial_volume_m3_kg;
   if(!std::isfinite(out.shock_speed_m_s)||!std::isfinite(out.particle_velocity_jump_m_s))
    throw std::runtime_error("Shock velocity unrepresentable");
  }
  out.tp_result=std::move(p.result);
  out.used_condensate_only_probe=used_condensate_only_probe;
  out.internal_energy_J_kg=p.u;
  out.hugoniot_residual_J_kg=p.f;
  out.energy_scale_J_kg=p.scale;
  out.temperature_bracket_K={lo,hi};
  out.iterations=it;
  if(r.allow_condensed) {
   out.warnings.push_back("Shock calculation uses equilibrium of the supplied species and gas volume only. Physical condensate volume is ignored. Continuity and global uniqueness are unverified.");
  } else {
   out.warnings.push_back("PS is interpreted using Rankine–Hugoniot conservation; equivalence to ASTRA is unverified. Only the supplied gas species are considered; phase stability, initial entropy, continuity between probes and global uniqueness are unverified.");
  }
  return out;
 };
 // The energy jump can be tiny compared with the absolute enthalpy reference.
 // Refuse the state when floating-point cancellation prevents even 1e-8
 // relative resolution of that jump; never accept an endpoint merely because
 // its residual is small compared with the absolute energy.
 const auto converged=[&](const Probe& p){
  if(std::abs(p.f)>tol*p.scale)return false;
  const double uncertainty=128*std::numeric_limits<double>::epsilon()*p.scale;
  const double jump_tolerance=1e-8*p.jump_scale;
  if(!std::isfinite(uncertainty)||!std::isfinite(jump_tolerance)||jump_tolerance<=uncertainty)
   throw std::runtime_error("Shock energy jump is below numerical resolution");
  return std::abs(p.f)<=std::min(tol*p.scale,jump_tolerance);
 };
 auto a=probe(lo);
 if(r.check_boundary) {
  if(!converged(a))throw ShockEnergyUnbracketed("Shock energy target missed at boundary");
  return finish(std::move(a),0);
 }
 auto b=probe(hi);
 // For PS the supplied temperature endpoints are inclusive even when
 // rounding places a verified endpoint just outside a strict sign change.
 const bool bracketed=a.f<=0 && b.f>=0;
 if(bracketed || r.allow_expansion_state) {
  const bool am=converged(a),bm=converged(b);
  if(am && bm)throw std::runtime_error("Ambiguous shock bracket");
  if(am)return finish(std::move(a),0);
  if(bm)return finish(std::move(b),0);
 }
 if(!bracketed)throw ShockEnergyUnbracketed(a.f,b.f);
 for(unsigned i=1;i<=200;++i){checkpoint(budget);double t=lo+(hi-lo)/2;if(t==lo||t==hi)throw std::runtime_error("Shock bracket exhausted");auto p=probe(t);if(p.f<a.f-tol*p.scale||p.f>b.f+tol*p.scale)throw std::runtime_error("Shock energy is not monotonic in bracket");if(converged(p))return finish(std::move(p),i);if(p.f<0){lo=t;a=std::move(p);}else{hi=t;b=std::move(p);}}
 throw std::runtime_error("Shock iteration limit reached");
}
ShockResult solve_shock_ps(const ShockRequest& r,const std::vector<Species>& data){
 CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));auto req=r;if(!req.budget)req.budget=&local;
 return solve_shock_ps_with_evaluator(req,data,[&](double t){Request q{t,req.final_pressure_Pa,req.element_moles,req.candidates,req.ionized};q.fixed_species=req.fixed_species;q.budget=req.budget;q.allow_negligible_traces=req.allow_negligible_traces;return solve(q,data);});
}
}
