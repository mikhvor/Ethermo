#include "mx_ps.hpp"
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
 if(s.synthetic||s.intervals.empty())throw std::runtime_error("MX P,S requires NASA9 intervals: "+s.name);
 auto v=s.intervals;std::sort(v.begin(),v.end(),[](const Interval&a,const Interval&b){return a.minimum_K<b.minimum_K;});
 double covered=lo;
 for(size_t i=0;i<v.size();++i){const auto& a=v[i];
  if(!std::isfinite(a.minimum_K)||!std::isfinite(a.maximum_K)||a.minimum_K<=0||a.maximum_K<=a.minimum_K || std::any_of(a.coefficients.begin(),a.coefficients.end(),[](double x){return !std::isfinite(x);}))throw std::runtime_error("Invalid MX P,S interval: "+s.name);
  if(i && a.minimum_K<v[i-1].maximum_K && a.minimum_K<=hi && v[i-1].maximum_K>=lo)throw std::runtime_error("Overlapping MX P,S intervals: "+s.name);
  if(i && a.minimum_K==v[i-1].maximum_K && crosses_thermo_boundary(s,a.minimum_K,lo,hi)){Species left=s,right=s;left.intervals={v[i-1]};right.intervals={a};const auto p=nasa_properties(left,a.minimum_K),q=nasa_properties(right,a.minimum_K);double hs=std::max({gas_constant*a.minimum_K,std::abs(p.h_J_mol),std::abs(q.h_J_mol)}),ss=std::max({gas_constant,std::abs(p.s_J_mol_K),std::abs(q.s_J_mol_K)});if(!std::isfinite(hs)||!std::isfinite(ss)||std::abs(p.h_J_mol-q.h_J_mol)>1e-8*hs||std::abs(p.s_J_mol_K-q.s_J_mol_K)>1e-8*ss)throw std::runtime_error("Discontinuous MX P,S data: "+s.name);}
  if(covered>=hi||a.maximum_K<covered)continue;if(a.minimum_K>covered)throw std::runtime_error("Missing MX P,S data: "+s.name);covered=std::max(covered,a.maximum_K);
 }
 if(covered<hi || (lo==hi && !thermo_interval_at(s,lo)))throw std::runtime_error("MX P,S bracket outside data: "+s.name);
}
}
void validate_mx_ps_species_range(const Species& s,double lo,double hi){ranges(s,lo,hi);}
PSResult solve_mx_ps_with_evaluator(const PSRequest& r,const std::vector<Species>& data,const std::vector<std::string>& gas,const std::vector<std::vector<std::string>>& groups,const std::vector<unsigned>& ids,const std::function<IdealTPResult(double)>& eval,unsigned limit,InverseDomain domain){
 check(r.budget);
 if(r.ionized||!r.fixed_species.empty()||!eval||groups.size()!=ids.size()||!std::isfinite(r.pressure_Pa)||r.pressure_Pa<=0||!std::isfinite(r.entropy_J_per_K)||!std::isfinite(r.minimum_K)||!std::isfinite(r.maximum_K)||r.minimum_K<=0||!valid_inverse_domain(domain,r.minimum_K,r.maximum_K))throw std::runtime_error("Invalid MX P,S request");
 std::vector<std::string> ordered=gas;std::vector<size_t> expected(gas.size(),0);std::set<std::string> unique;
 std::set<unsigned> used_ids;
 for(size_t k=0;k<groups.size();++k){if(groups[k].empty()||ids[k]>2||(ids[k]==0&&groups[k].size()!=1)||(ids[k] && !used_ids.insert(ids[k]).second))throw std::runtime_error("Invalid MX phase group");for(const auto& n:groups[k]){ordered.push_back(n);expected.push_back(k+1);}}
 if(ordered.empty())throw std::runtime_error("MX P,S has no species");
 const bool has_solution=std::any_of(ids.begin(),ids.end(),[](unsigned id){return id!=0;});
 for(size_t i=0;i<ordered.size();++i){check(r.budget);if(!unique.insert(ordered[i]).second)throw std::runtime_error("Duplicate MX P,S species");const auto& s=find_species(data,ordered[i]);if(s.charge||s.condensed!=(expected[i]!=0))throw std::runtime_error("Invalid MX P,S phase");ranges(s,r.minimum_K,r.maximum_K);}
 if(std::set<std::string>(r.candidates.begin(),r.candidates.end())!=unique||r.candidates.size()!=unique.size())throw std::runtime_error("MX P,S candidates do not match phase groups");
 struct Probe{Result result;double scale;std::vector<bool> active;};
 auto probe=[&](double t){check(r.budget);auto raw=eval(t);check(r.budget);auto& v=raw.result;
  if(v.temperature_K!=t||v.pressure_Pa!=r.pressure_Pa||v.ionized||v.ideal_solution_model!=has_solution||!std::isfinite(v.max_kkt_residual)||v.max_kkt_residual<0||v.max_kkt_residual>1e-8||v.amounts.size()!=ordered.size()||raw.phase_indices!=expected)throw std::runtime_error("Invalid MX P,S equilibrium");
  std::vector<double> total(groups.size()+1,0);ElementVector atoms{};
  for(size_t i=0;i<ordered.size();++i){check(r.budget);const auto& a=v.amounts[i];const auto& s=find_species(data,ordered[i]);if(a.name!=ordered[i]||a.condensed!=s.condensed||a.charge||a.solution_group!=(expected[i]?ids[expected[i]-1]:0)||!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Invalid MX P,S amount");total[expected[i]]+=a.moles;for(size_t e=0;e<element_count;++e)atoms[e]+=a.moles*s.atoms[e];}
  double atom_sum=0;for(size_t e=0;e<element_count;++e){const double b=r.element_moles[e];if(!std::isfinite(b)||b<0||!std::isfinite(atoms[e])||(b==0?atoms[e]!=0:std::abs(atoms[e]/b-1)>1e-9))throw std::runtime_error("MX P,S balance failed");atom_sum+=b;}
  detail::verify_mx_trace_properties(v,data,r.element_moles,r.allow_negligible_traces);
  if(total[0]==0){if(v.properties.ideal_gas_volume_m3!=0)throw std::runtime_error("MX P,S gas volume failed");}else{double volume=std::exp(std::log(total[0])+std::log(gas_constant)+std::log(t)-std::log(r.pressure_Pa));if(!std::isfinite(volume)||volume<std::numeric_limits<double>::min()||!std::isfinite(v.properties.ideal_gas_volume_m3)||std::abs(v.properties.ideal_gas_volume_m3-volume)>1e-9*volume)throw std::runtime_error("MX P,S gas volume failed");}
  double entropy=0,absolute=0;for(size_t i=0;i<ordered.size();++i){check(r.budget);const auto& a=v.amounts[i];if(a.moles==0)continue;const auto phase=expected[i];if(!std::isfinite(total[phase])||total[phase]<=0)throw std::runtime_error("Invalid MX P,S phase total");const auto p=nasa_properties(find_species(data,a.name),t);double correction=0;if(phase==0 || ids[phase-1]!=0)correction=std::log(a.moles)-std::log(total[phase]);if(phase==0)correction+=std::log(r.pressure_Pa)-std::log(standard_pressure);const double part=a.moles*(p.s_J_mol_K-gas_constant*correction);if(!std::isfinite(part))throw std::runtime_error("Invalid MX P,S entropy");entropy+=part;absolute+=std::abs(part);}
  const double scale=std::max({absolute,std::abs(r.entropy_J_per_K),gas_constant*atom_sum});if(!std::isfinite(scale)||scale<=0||!std::isfinite(entropy)||!std::isfinite(v.properties.entropy_J_per_K)||std::abs(entropy-v.properties.entropy_J_per_K)>1e-9*scale)throw std::runtime_error("MX P,S entropy verification failed");
  std::vector<bool> active;for(double n:total){if(!std::isfinite(n))throw std::runtime_error("Invalid MX P,S phase amount");active.push_back(n>0);}return Probe{std::move(v),scale,std::move(active)};
 };
 double lo=r.minimum_K,hi=r.maximum_K;
 auto finish=[&](Probe p,unsigned it){const double t=p.result.temperature_K,delta=std::max((r.maximum_K-r.minimum_K)*1e-4,std::abs(t)*1e-7);for(double neighbor:{std::max(r.minimum_K,t-delta),std::min(r.maximum_K,t+delta)}){if(neighbor==t)continue;auto adjacent=probe(neighbor);if(adjacent.active!=p.active || std::abs(adjacent.result.properties.entropy_J_per_K-p.result.properties.entropy_J_per_K)<=64*std::numeric_limits<double>::epsilon()*std::max(p.scale,adjacent.scale))throw std::runtime_error("MX P,S local phase or entropy ambiguity");}PSResult out;out.tp_result=std::move(p.result);out.target_entropy_J_per_K=r.entropy_J_per_K;out.entropy_residual_J_per_K=out.tp_result.properties.entropy_J_per_K-r.entropy_J_per_K;out.entropy_scale_J_per_K=p.scale;out.temperature_bracket_K={lo,hi};out.iterations=it;out.warnings.push_back("MX P,S: phase stability and continuity between evaluated points and global uniqueness are not established; condensed volume is unavailable.");return out;};
 const double tol=r.refine_entropy ? 1e-12 : 1e-10;
 auto a=probe(lo);double fa=a.result.properties.entropy_J_per_K-r.entropy_J_per_K;
 const bool am=std::abs(fa)<=tol*a.scale;
 if(domain==InverseDomain::table_node){
  if(!am && fa>0)throw PSIntervalAboveTarget("MX P,S root not bracketed");
  if(!am)throw InverseRootNotBracketed("MX P,S root not bracketed");
  return finish(std::move(a),0);
 }
 auto b=probe(hi);double fb=b.result.properties.entropy_J_per_K-r.entropy_J_per_K;
 // Reject changing active sets: latent heat and discontinuous phase selection
 // need a separate phase-boundary treatment, not interpolation.
 if(a.active!=b.active)throw PSPhaseMismatch("MX P,S bracket changes active phases");
 const bool bm=std::abs(fb)<=tol*b.scale;
 if(am&&bm)throw std::runtime_error("Ambiguous MX P,S root");
 if(am)return finish(std::move(a),0);
 if(bm)return finish(std::move(b),0);
 if(fa>0 && fb>fa && std::isfinite(fb))throw PSIntervalAboveTarget("MX P,S root not bracketed");
 if(!(fa<0&&fb>0))throw InverseRootNotBracketed("MX P,S root not bracketed");
 for(unsigned i=1;i<=limit;++i){check(r.budget);double t=lo+(hi-lo)/2;if(t==lo||t==hi)throw std::runtime_error("MX P,S bracket exhausted");auto p=probe(t);if(p.active!=a.active)throw PSPhaseMismatch("MX P,S bracket changes active phases");double f=p.result.properties.entropy_J_per_K-r.entropy_J_per_K;if(!std::isfinite(f)||f<fa-tol*p.scale||f>fb+tol*p.scale)throw std::runtime_error("MX P,S entropy is not monotonic");if(std::abs(f)<=tol*p.scale)return finish(std::move(p),i);if(f<0){lo=t;fa=f;}else{hi=t;fb=f;}}
 throw std::runtime_error("MX P,S iteration limit");
}
}
