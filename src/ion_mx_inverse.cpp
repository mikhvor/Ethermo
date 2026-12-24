#include "ion_mx_inverse.hpp"
#include "mx_ps.hpp"
#include "fixed_charge_check.hpp"
#include "mx_gas_traces.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace ethermo {
namespace {
void check(const CalculationBudget* b){if(b)b->checkpoint();}
void ranges(const Species& s,double lo,double hi){
 if(s.synthetic||s.intervals.empty())throw std::runtime_error("Ion MX inverse requires NASA9 intervals: "+s.name);
 auto v=s.intervals;std::sort(v.begin(),v.end(),[](const Interval&a,const Interval&b){return a.minimum_K<b.minimum_K;});
 double covered=lo;
 for(size_t i=0;i<v.size();++i){const auto& a=v[i];
  if(!std::isfinite(a.minimum_K)||!std::isfinite(a.maximum_K)||a.minimum_K<=0||a.maximum_K<=a.minimum_K || std::any_of(a.coefficients.begin(),a.coefficients.end(),[](double x){return !std::isfinite(x);}))throw std::runtime_error("Invalid Ion MX inverse interval: "+s.name);
  if(i && a.minimum_K<v[i-1].maximum_K && a.minimum_K<=hi && v[i-1].maximum_K>=lo)throw std::runtime_error("Overlapping Ion MX inverse intervals: "+s.name);
  if(i && a.minimum_K==v[i-1].maximum_K && crosses_thermo_boundary(s,a.minimum_K,lo,hi)){Species left=s,right=s;left.intervals={v[i-1]};right.intervals={a};const auto p=nasa_properties(left,a.minimum_K),q=nasa_properties(right,a.minimum_K);double hs=std::max({gas_constant*a.minimum_K,std::abs(p.h_J_mol),std::abs(q.h_J_mol)}),ss=std::max({gas_constant,std::abs(p.s_J_mol_K),std::abs(q.s_J_mol_K)});if(!std::isfinite(hs)||!std::isfinite(ss)||std::abs(p.h_J_mol-q.h_J_mol)>1e-8*hs||std::abs(p.s_J_mol_K-q.s_J_mol_K)>1e-8*ss)throw std::runtime_error("Discontinuous Ion MX inverse data: "+s.name);}
  if(covered>=hi||a.maximum_K<covered)continue;if(a.minimum_K>covered)throw std::runtime_error("Missing Ion MX inverse data: "+s.name);covered=std::max(covered,a.maximum_K);
 }
 if(covered<hi || (lo==hi && !thermo_interval_at(s,lo)))throw std::runtime_error("Ion MX inverse bracket outside data: "+s.name);
}
}
void validate_ion_mx_species_range(const Species& s,double lo,double hi){ranges(s,lo,hi);}
IonMXInverseResult solve_ion_mx_inverse(const IonMXInverseRequest& r,IonMXProperty property,const std::vector<Species>& data,const std::vector<std::string>& gas,const std::vector<std::vector<std::string>>& groups,const std::vector<unsigned>& ids,const std::function<IdealTPResult(double)>& eval,unsigned limit,InverseDomain domain){
 check(r.budget);
 if((property!=IonMXProperty::enthalpy && property!=IonMXProperty::entropy)||!eval||groups.size()!=ids.size()||!std::isfinite(r.pressure_Pa)||r.pressure_Pa<=0||!std::isfinite(r.target)||!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||!valid_inverse_domain(domain,r.minimum_K,r.maximum_K))throw std::runtime_error("Invalid Ion MX inverse request");
 std::vector<std::string> ordered=gas;std::vector<size_t> expected(gas.size(),0);std::set<std::string> unique;
 std::set<unsigned> used_ids;
 for(size_t k=0;k<groups.size();++k){if(groups[k].empty()||ids[k]>2||(ids[k]==0&&groups[k].size()!=1)||(ids[k] && !used_ids.insert(ids[k]).second))throw std::runtime_error("Invalid MX phase group");for(const auto& n:groups[k]){ordered.push_back(n);expected.push_back(k+1);}}
 if(std::find(gas.begin(),gas.end(),"e-")==gas.end())throw std::runtime_error("Ion MX requires e-");
 const auto& electron=find_species(data,"e-"); if(electron.charge!=-1 || electron.condensed || std::any_of(electron.atoms.begin(),electron.atoms.end(),[](double x){return x!=0;}))throw std::runtime_error("Invalid electron");
 if(ordered.empty())throw std::runtime_error("Ion MX inverse has no species");
 const bool has_solution=std::any_of(ids.begin(),ids.end(),[](unsigned id){return id!=0;});
 for(size_t i=0;i<ordered.size();++i){check(r.budget);if(!unique.insert(ordered[i]).second)throw std::runtime_error("Duplicate Ion MX inverse species");const auto& s=find_species(data,ordered[i]);if((s.condensed && s.charge)||s.condensed!=(expected[i]!=0))throw std::runtime_error("Invalid Ion MX inverse phase");ranges(s,r.minimum_K,r.maximum_K);}
 if(std::set<std::string>(r.candidates.begin(),r.candidates.end())!=unique||r.candidates.size()!=unique.size())throw std::runtime_error("Ion MX inverse candidates do not match phase groups");
 struct Probe{Result result;double scale;std::vector<bool> active;};
 auto probe=[&](double t){check(r.budget);auto raw=eval(t);check(r.budget);auto& v=raw.result;
  if(v.temperature_K!=t||v.pressure_Pa!=r.pressure_Pa||!v.ionized||v.ideal_solution_model!=has_solution||!std::isfinite(v.max_kkt_residual)||v.max_kkt_residual<0||v.max_kkt_residual>1e-8||v.amounts.size()!=ordered.size()||raw.phase_indices!=expected)throw std::runtime_error("Invalid Ion MX inverse equilibrium");
  std::vector<double> total(groups.size()+1,0);ElementVector atoms{}; double positive=0,negative=0;
  for(size_t i=0;i<ordered.size();++i){check(r.budget);const auto& a=v.amounts[i];const auto& s=find_species(data,ordered[i]);if(a.name!=ordered[i]||a.condensed!=s.condensed||a.charge!=s.charge||a.solution_group!=(expected[i]?ids[expected[i]-1]:0)||!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Invalid Ion MX inverse amount");total[expected[i]]+=a.moles; if(a.charge>0)positive+=a.moles*static_cast<double>(a.charge); else negative-=a.moles*static_cast<double>(a.charge);for(size_t e=0;e<element_count;++e)atoms[e]+=a.moles*s.atoms[e];}
  double atom_sum=0;for(size_t e=0;e<element_count;++e){const double b=r.element_moles[e];if(!std::isfinite(b)||b<0||!std::isfinite(atoms[e])||(b==0?atoms[e]!=0:std::abs(atoms[e]/b-1)>1e-9))throw std::runtime_error("Ion MX inverse balance failed");atom_sum+=b;}
  if(!std::isfinite(positive)||!std::isfinite(negative)||!std::isfinite(v.charge_residual_mol))throw std::runtime_error("Invalid ion charge");
  detail::verify_mx_trace_properties(v,data,r.element_moles,r.allow_negligible_traces);
  if(total[0]>0)detail::verify_ionized_charge(v,positive,negative,{},r.allow_negligible_traces,"Ion charge balance failed");
  if(total[0]==0 && (positive!=0 || negative!=0 || v.charge_residual_mol!=0))throw std::runtime_error("Charge without gas");
  if(total[0]==0){if(v.properties.ideal_gas_volume_m3!=0)throw std::runtime_error("Ion MX inverse gas volume failed");}else{double volume=std::exp(std::log(total[0])+std::log(gas_constant)+std::log(t)-std::log(r.pressure_Pa));if(!std::isfinite(volume)||volume<std::numeric_limits<double>::min()||!std::isfinite(v.properties.ideal_gas_volume_m3)||std::abs(v.properties.ideal_gas_volume_m3-volume)>1e-9*volume)throw std::runtime_error("Ion MX inverse gas volume failed");}
  double entropy=0,absolute=0,enthalpy=0,enthalpy_abs=0;for(size_t i=0;i<ordered.size();++i){check(r.budget);const auto& a=v.amounts[i];if(a.moles==0)continue;const auto phase=expected[i];if(!std::isfinite(total[phase])||total[phase]<=0)throw std::runtime_error("Invalid Ion MX inverse phase total");const auto p=nasa_properties(find_species(data,a.name),t);double correction=0;if(phase==0 || ids[phase-1]!=0)correction=std::log(a.moles)-std::log(total[phase]);if(phase==0)correction+=std::log(r.pressure_Pa)-std::log(standard_pressure);const double part=a.moles*(p.s_J_mol_K-gas_constant*correction);if(!std::isfinite(part))throw std::runtime_error("Invalid Ion MX inverse entropy");entropy+=part;absolute+=std::abs(part); const double hp=a.moles*p.h_J_mol; if(!std::isfinite(hp))throw std::runtime_error("Invalid enthalpy"); enthalpy+=hp; enthalpy_abs+=std::abs(hp);}
  const double sscale=std::max({absolute,gas_constant*atom_sum,1.0}); const double hscale=std::max({enthalpy_abs,gas_constant*t*atom_sum,1.0}); const double scale=std::max(property==IonMXProperty::entropy?sscale:hscale,std::abs(r.target));if(!std::isfinite(scale)||scale<=0||!std::isfinite(entropy)||!std::isfinite(v.properties.entropy_J_per_K)||std::abs(entropy-v.properties.entropy_J_per_K)>1e-9*sscale)throw std::runtime_error("Ion MX inverse entropy verification failed");
  if(!std::isfinite(enthalpy)||!std::isfinite(v.properties.enthalpy_J)||std::abs(enthalpy-v.properties.enthalpy_J)>1e-9*hscale)throw std::runtime_error("MX enthalpy verification failed");
  std::vector<bool> active;for(double n:total){if(!std::isfinite(n))throw std::runtime_error("Invalid Ion MX inverse phase amount");active.push_back(n>0);}return Probe{std::move(v),scale,std::move(active)};
 };
 auto value=[&](const Probe& p){return property==IonMXProperty::entropy?p.result.properties.entropy_J_per_K:p.result.properties.enthalpy_J;};
 double lo=r.minimum_K,hi=r.maximum_K;
 auto finish=[&](Probe p,unsigned it){const double t=p.result.temperature_K,delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}){if(neighbor==t)continue;auto adjacent=probe(neighbor);if(adjacent.active!=p.active || std::abs(value(adjacent)-value(p))<=64*std::numeric_limits<double>::epsilon()*std::max(p.scale,adjacent.scale))throw std::runtime_error("Ion MX inverse local phase or entropy ambiguity");}IonMXInverseResult out;out.tp_result=std::move(p.result);out.target=r.target;out.residual=(property==IonMXProperty::entropy?out.tp_result.properties.entropy_J_per_K:out.tp_result.properties.enthalpy_J)-r.target;out.scale=p.scale;out.temperature_bracket_K={lo,hi};out.iterations=it;out.warnings.push_back("Ion MX inverse: phase stability and continuity between evaluated points and global uniqueness are not established; condensed volume is unavailable.");return out;};
 const double tol=r.refine_entropy && property==IonMXProperty::entropy ? 1e-12 : 1e-10;
 auto a=probe(lo);double fa=value(a)-r.target;
 const bool am=std::abs(fa)<=tol*a.scale;
 if(domain==InverseDomain::table_node){
  if(!am && fa>0 && property==IonMXProperty::entropy)throw PSIntervalAboveTarget("Ion MX inverse root not bracketed");
  if(!am)throw InverseRootNotBracketed("Ion MX inverse root not bracketed");
  return finish(std::move(a),0);
 }
 auto b=probe(hi);double fb=value(b)-r.target;
 // Reject changing active sets: latent heat and discontinuous phase selection
 // need a separate phase-boundary treatment, not interpolation.
 const auto changed=[&] {
  if(property==IonMXProperty::entropy)throw PSPhaseMismatch("Ion MX inverse bracket changes active phases");
  throw std::runtime_error("Ion MX inverse bracket changes active phases");
 };
 if(a.active!=b.active)changed();
 const bool bm=std::abs(fb)<=tol*b.scale;
 if(am&&bm)throw std::runtime_error("Ambiguous Ion MX inverse root");
 if(am)return finish(std::move(a),0);
 if(bm)return finish(std::move(b),0);
 if(fa>0 && fb>fa && std::isfinite(fb) && property==IonMXProperty::entropy)throw PSIntervalAboveTarget("Ion MX inverse root not bracketed");
 if(!(fa<0&&fb>0))throw InverseRootNotBracketed("Ion MX inverse root not bracketed");
 for(unsigned i=1;i<=limit;++i){check(r.budget);double t=lo+(hi-lo)/2;if(t==lo||t==hi)throw std::runtime_error("Ion MX inverse bracket exhausted");auto p=probe(t);if(p.active!=a.active)changed();double f=value(p)-r.target;if(!std::isfinite(f)||f<fa-tol*p.scale||f>fb+tol*p.scale)throw std::runtime_error("Ion MX inverse entropy is not monotonic");if(std::abs(f)<=tol*p.scale)return finish(std::move(p),i);if(f<0){lo=t;fa=f;}else{hi=t;fb=f;}}
 throw std::runtime_error("Ion MX inverse iteration limit");
}
}
