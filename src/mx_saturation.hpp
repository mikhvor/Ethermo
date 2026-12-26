#pragma once
#include "condensed_tv.hpp"
#include "mx_balance_projection.hpp"
#include "mx_gas_traces.hpp"
#include "centered_determinant.hpp"
#include "ideal_equilibrium.hpp"
#include <limits>

namespace ethermo::detail {
// A nearly condensed ternary solution can give a singular starting
// partition. A verified neighboring state supplies only a seed. Recheck
// equilibrium at the requested pressure with the same phases and feed.
template<class Solve,class Refine>
std::optional<IdealTPResult> molecular_mx_start(const IdealTPRequest& request,
        const std::vector<Species>& data,Solve solve,Refine refine) {
 if(!needs_molecular_seed(request,data))return {};
 const auto checkpoint=[&](){if(request.budget)request.budget->checkpoint();};
 try {return solve(request);}
 catch(const std::runtime_error&) {checkpoint();}
 if(std::none_of(request.condensed_groups.begin(),request.condensed_groups.end(),
                 [](const auto& group){return group.size()==3;}))return {};
 for(double factor:{2.,.5}) {
  auto probe=request;
  probe.pressure_Pa*=factor;
  if(!std::isfinite(probe.pressure_Pa) || probe.pressure_Pa<std::numeric_limits<double>::min())continue;
  try {
   const auto state=solve(probe);
   return refine(state.result);
  } catch(const std::runtime_error&) {checkpoint();}
 }
 return {};
}

// Both solution members are distinct monatomic species. Optional gas
// carriers and prescribed ions have their own balance equations.
template<class Kernel,class Phases>
typename Kernel::KernelResult solve_atomic_binary(Kernel& kernel,const Phases& phases,
        const std::vector<double>& b,double scale,std::vector<double> lambda,
        const std::vector<double>& amounts,const std::vector<size_t>& active){
 const auto& gas=phases.front();
 try {return kernel.solve_active(phases,b,scale,lambda,amounts,active,0);}
 catch(const PhaseRefinementError&) {
  // A vapor-rich initial guess can eject a stable solution from the
  // active set. Dilute the more volatile component by the initial
  // pressure ratio, then try the opposite orientation. Only the two
  // starting activities change. The solution stays normalized.
  const auto vapor=kernel.eval(gas,lambda);
  const auto& group=phases[1].members;
  size_t element[2];
  for(size_t j=0;j<2;++j) {
   const auto& atoms=group[j].a;
   element[j]=std::find(atoms.begin(),atoms.end(),1.)-atoms.begin();
   if(element[j]>=b.size())throw;
  }
  const auto loss=[&](size_t e){return vapor.mean[e]/b[e];};
  const size_t first=loss(element[0])>=loss(element[1])?0:1;
  const double ratio=std::exp(std::min(0.,gas.target-vapor.logz));
  // The pressure ratio can overestimate dilution if the gas is
  // mostly molecular. Bracket less extreme compositions as well.
  for(double dilute:{ratio/(1+ratio),.1,.01,.001})for(size_t side:{first,1-first}) {
   if(dilute<std::numeric_limits<double>::min())continue;
   lambda[element[side]]=group[side].g+std::log(dilute);
   lambda[element[1-side]]=group[1-side].g+std::log1p(-dilute);
   try{return kernel.solve_active(phases,b,scale,lambda,amounts,active,0);}
   catch(const PhaseRefinementError&){ /* Try the next initial activity. */ }
  }
  throw;
 }
}

// Two binary solutions can exchange the same pair of elements, e.g.
// (Na,K) and (NaCl,KCl). At zero potentials a gas cluster may dominate
// the Jacobian. Start from the gas-free partition and let solve_active
// test vapour stability, change phases and verify the full equations.
template<class Kernel,class Phases>
bool start_paired_solutions(Kernel& kernel,const Phases& phases,const std::vector<double>& inventory,double scale,
        std::vector<double>& lambda,std::vector<double>& amounts,std::vector<size_t>& active) {
 using V=std::vector<double>;
 if(inventory.size()!=3 || phases.size()!=3 || phases[1].members.size()!=2 || phases[2].members.size()!=2)
  return false;
 const auto& a=phases[1].members[0];
 const auto& b=phases[1].members[1];
 const auto& pair=phases[2].members;
 V change(3);
 for(size_t i=0;i<3;++i)change[i]=a.a[i]-b.a[i];
 for(size_t j=0;j<2;++j){
  const auto& c=pair[j];
  const auto& d=pair[1-j];
  size_t i=0;
  while(i<3 && change[i]==c.a[i]-d.a[i])++i;
  if(i<3)continue;
  try {
   // inventory = n*b + m*d + left*change. Project the unscaled input
   // directly onto each balance. Subtracting rounded totals can erase
   // an entire metal phase when almost all the feed is bound in salts.
   const double det=exact_centered_determinant(b.a,d.a,change);
   if(det==0)return false;
   const auto project=[&](const V& l,const V& r){
    return exact_centered_determinant(inventory,l,r)/det/scale;
   };
   const double n=project(d.a,change),m=project(change,b.a);
   const double left=project(b.a,d.a),right=project(c.a,a.a);
   for(double amount:{n,m,left,right})
    if(!std::isfinite(amount) || amount<std::numeric_limits<double>::min())return false;
   const double left_minus_m=project(b.a,c.a),left_minus_n=project(a.a,d.a);
   // The split of a and c is monotone in change · lambda.
   const double first=a.g-b.g,second=c.g-d.g;
   const double ratio=std::log(left)-std::log(right);
   double lo=std::min(first,second)+ratio,hi=std::max(first,second)+ratio;
   const auto log_fraction=[](double t){return std::min(t,0.)-std::log1p(std::exp(-std::abs(t)));};
   for(unsigned step=0;step<64;++step){
    const double t=lo+(hi-lo)*.5;
    if(t==lo || t==hi)break;
    // Compare the smaller fractions directly. Near complementary
    // endpoints the large terms round to one and hide the split.
    const auto fraction=[&](double s){return std::exp(log_fraction(s));};
    const bool below=t<first ?
        (t<second ? n*fraction(t-first)+m*fraction(t-second)<left
                  : n*fraction(t-first)-m*fraction(second-t)<left_minus_m) :
        (t<second ? m*fraction(t-second)-n*fraction(first-t)<left_minus_n
                  : n*fraction(first-t)+m*fraction(second-t)>right);
    if(below)lo=t;else hi=t;
   }
   const double t=lo+(hi-lo)*.5;
   lambda=kernel.linear({b.a,d.a,change},{b.g+log_fraction(first-t),d.g+log_fraction(second-t),t});
   if(!std::isfinite(kernel.norm(lambda)))return false;
   amounts={0,n,m};
   active={1,2};
   return true;
  } catch(const TPSingularError&){return false;}
 }
 return false;
}

inline std::array<double,3> solution_triple(const ElementVector& atoms,const std::vector<int>& core){
 return {atoms[core[0]],atoms[core[1]],atoms[core[2]]};
}

// The standard Newton iteration can pass all bulk tolerances with a
// fictitious vapor, or with the wrong sign of a very small excess.
inline void check_binary_traces(const Request& req,const IdealTPRequest& request,
        const std::vector<int>& active_elements,const std::vector<int>& recovered_core,
        const std::vector<const Species*>& ordered,const Result& result,double gas_moles,bool project_balances=false){
 if(active_elements.size()<2 || (active_elements.size()==2 && !project_balances))return;
 std::vector<int> core=recovered_core;
 // A conventional start may converge on bulk balances before resolving
 // the vapor traces. Certify the same output regardless of starting point.
 if(project_balances || (active_elements.size()>3 &&
    std::count_if(request.condensed_groups.begin(),request.condensed_groups.end(),
        [](const auto& group){return group.size()>1;})==2)) {
  if(core.empty()) {
   const auto split=ordered.begin()+request.gas_species.size();
   std::vector<const Species*> gases(ordered.begin(),split),solids(split,ordered.end());
   core=coupled_phase_elements(req,active_elements,{gases,{}},{solids,{}});
  }
  // Project FIX against the original feed before rounding the
  // free inventory. Subtracting MgO must not change O - Mg - Ca.
  if(core.size()>3 || (project_balances && (core.size()==2 ||
    (core.size()==3 && request.pinned_feed)))) {
   std::vector<double> amounts;
   for(const auto& item:result.amounts)amounts.push_back(item.moles);
   MXBalanceProjection{req,active_elements,ordered,request.pinned_feed}.verify(amounts);
   return;
  }
 }
 if(request.gas_species.empty())return;
 if(core.empty()){
  size_t first=ordered.size(),offset=request.gas_species.size(),pairs=0;
  for(const auto& group:request.condensed_groups){
   if(group.size()>1){
    if(group.size()!=2 || ++pairs>2)return;
    first=offset;
   }
   offset+=group.size();
  }
  if(!pairs)return;
  // With two solutions, a nearly stoichiometric feed can leave only
  // a trace of excess metal in the gas even when both salts are abundant.
  if(pairs==1 && active_elements.size()==3 && result.amounts[first].moles==0)return;
  const auto split=ordered.begin()+request.gas_species.size();
  std::vector<const Species*> gases(ordered.begin(),split),solids(split,ordered.end());
  core=coupled_phase_elements(req,active_elements,{gases,{}},{solids,{}});
 }
 if(core.size()!=3)return;
 if(gas_moles==0){
  // Two independent columns alone have no third, nontrivial trace
  // balance. The unscaled inventory must lie exactly in their span.
  std::vector<const Species*> present;
  for(size_t i=0;i<ordered.size();++i)
   if(result.amounts[i].moles>0)present.push_back(ordered[i]);
  if(present.size()==2 && independent_condensates(present,req.element_moles)){
   if(exact_centered_determinant(solution_triple(req.element_moles,core),solution_triple(present[0]->atoms,core),
                                 solution_triple(present[1]->atoms,core))!=0)
    throw TPNumericalError("Nonzero excess in gas-free MX solution");
   return;
  }
 }
 verify_solution_traces(req,core,ordered,result);
}

// In a gas-free state the feed fixes both solution amounts. Starting
// at equal activities could predict an unstable vapor at the very first
// trial, even though the actual mixture has a lower vapor pressure.
inline double feed_log_ratio(const Request& req,const std::vector<int>& active_elements,
                              const Species& left,const Species& right){
 const auto feed=solution_triple(req.element_moles,active_elements);
 const auto a=solution_triple(left.atoms,active_elements),b=solution_triple(right.atoms,active_elements);
 if(exact_centered_determinant(feed,a,b)!=0)return 0;
 for(size_t i=0;i<3;++i){
  std::array<double,3> axis{};
  axis[i]=1;
  const double first=exact_centered_determinant(feed,b,axis);
  const double second=exact_centered_determinant(a,feed,axis);
  if(first!=0 && second!=0 && std::signbit(first)==std::signbit(second))
   return std::log(std::abs(first))-std::log(std::abs(second));
 }
 return 0;
}

// A three-element inventory can sustain a binary solution together
// with two independent pure solids. Treating the two members as pure
// would require four constraints. Instead, use the three saturated
// solids to start Newton with the original solution activity equation.
template<class Kernel,class Phases>
std::optional<typename Kernel::KernelResult> refine_solution(
        Kernel& kernel,const Request& req,Phases& phases,const std::vector<double>& b,
        const std::vector<double>& n,std::vector<double> x,double scale,unsigned& iterations){
 using V=std::vector<double>;
 const size_t m=b.size();
 std::vector<size_t> active;
 for(size_t k=0;k<n.size();++k)if(n[k]>0){
  active.push_back(k);
  x.push_back(n[k]/scale);
 }
 if(req.volume_m3 ? (active.size()!=3 || active.front()!=0) : active.size()!=4)return {};
 // At fixed V the gas equation uses P=n_g RT/V, including its
 // derivative in the Newton system. Trial amounts are scaled.
 const auto trial=[&](const V& point){
  if(req.volume_m3)
   phases.front().target=std::log(point[m])+std::log(scale)+std::log(gas_constant)+
                         std::log(req.temperature_K)-std::log(*req.volume_m3)-std::log(standard_pressure);
  auto y=kernel.trial(phases,b,active,point);
  if(req.volume_m3)y.jac[m][m]-=1/point[m];
  return y;
 };
 for(int step=0;step<12 && iterations<12000;++step){
  if(req.budget)req.budget->checkpoint();
  for(size_t i=m;i<x.size();++i)
   if(!(x[i]>=std::numeric_limits<double>::min()) || !std::isfinite(x[i]*scale) ||
      x[i]*scale<std::numeric_limits<double>::min())return {};
  ++iterations;
  auto y=trial(x);
  const double err=kernel.norm(y.residual);
  if(!std::isfinite(err))return {};
  if(err<1e-12){
   (void)kernel.linear(y.jac,V(x.size(),1));
   for(size_t k=0;k<n.size();++k)
    if(n[k]==0 && !(y.phases[k].logz-phases[k].target < -1e-8))return {};
   return kernel.finish(phases,b,active,x,y,scale,iterations);
  }
  V rhs=y.residual;
  for(double& v:rhs)v=-v;
  const auto dx=kernel.linear(y.jac,rhs);
  if(!std::isfinite(kernel.norm(dx)))return {};
  double alpha=1;
  for(size_t i=m;i<x.size();++i)
   if(dx[i]<0)alpha=std::min(alpha,-.99*x[i]/dx[i]);
  bool accepted=false;
  for(int ls=0;ls<16;++ls){
   V next=x;
   for(size_t i=0;i<next.size();++i)next[i]+=alpha*dx[i];
   if(kernel.norm(trial(next).residual)<err){
    x=std::move(next);accepted=true;break;
   }
   alpha*=.5;
  }
  if(!accepted)return {};
 }
 return {};
}

// Near disappearance of a binary solution, the saturated pair may
// cease to bracket its composition. Use neutral atomic partial pressures
// from a pure-phase solve as initial element potentials. Active phases,
// stability and all amounts are recomputed with the original solution.
template<class Kernel,class Phases>
auto retry_from_pure(Kernel& kernel,Phases& phases,std::vector<double> b,
        const std::vector<const Species*>& ordered,const std::vector<size_t>& groups,
        const Result& pure,const Request& req,const std::vector<int>& elements,std::vector<int>& core,
        const FixedPhaseFeed* pinned_feed,const ElementVector* remaining=nullptr,bool molecular=false){
 // An unavailable initial guess says nothing about singularity. Let
 // the caller keep the original failure until an iteration starts.
 const auto fail=[](){throw TPNumericalError("MX pure-phase start unavailable");};
 if(elements.size()<2 || phases.empty() || groups.empty() || groups.front()!=0 ||
    groups.size()!=ordered.size() || ordered.size()!=pure.amounts.size() ||
    pure.temperature_K!=req.temperature_K || !(pure.pressure_Pa>0) || !std::isfinite(pure.pressure_Pa))fail();
 const auto gas_count=phases.front().members.size();
 const std::vector<const Species*> gases(ordered.begin(),ordered.begin()+gas_count);
 const std::vector<const Species*> solids(ordered.begin()+gas_count,ordered.end());
 core=coupled_phase_elements(req,elements,{gases,{}},{solids,{}});
 const bool paired=std::count_if(phases.begin()+1,phases.end(),
     [](const auto& phase){return phase.members.size()>1;})==2;
 if(b.size()<elements.size())fail();
 const size_t fixed=b.size()-elements.size();
 if(fixed && (!req.ionized || fixed>=gas_count))fail();
 const bool projected=fixed || molecular;
 // Two elements can span an oxide solution (Fe3O4 and Fe2O3).
 // FIX may supply the gas pressure without a third element.
 if(core.size()<2 || (core.size()==2 && !projected) ||
    (core.size()>3 && !paired && !projected))fail();
 const bool previous=pure.pressure_Pa!=req.pressure_Pa;
 if(previous && ((!projected && (!paired || core.size()<=3)) || pure.input_element_moles!=req.element_moles ||
                 pure.ionized!=req.ionized))fail();
 const double scale=*std::max_element(b.begin(),b.end());
 for(auto& n:b){n/=scale;if(!(n>1e-12))fail();}
 std::vector<double> n(phases.size());
 for(size_t i=0;i<ordered.size();++i){
  if(req.budget)req.budget->checkpoint();
  const auto& a=pure.amounts[i];
  if(groups[i]>=n.size() || a.name!=ordered[i]->name || !std::isfinite(a.moles) || a.moles<0)fail();
  n[groups[i]]+=a.moles;
 }
 if(!(n[0]>0) || !std::isfinite(n[0]))fail();
 std::vector<double> lambda(b.size(),INFINITY);
 const double pressure_term=previous ? std::log(pure.pressure_Pa)-std::log(standard_pressure) : phases.front().target;
 const double correction=pressure_term-std::log(n[0]);
 // Prescribed gases have their own amount coordinates. Use the
 // electron partial pressure to remove the charge potential from
 // each prescribed ion's chemical potential.
 double phi=0;
 if(projected && req.ionized) {
  size_t electron=0;
  while(electron<gas_count && ordered[electron]->name!="e-")++electron;
  if(electron==gas_count)fail();
  if(pure.amounts[electron].moles>0)
   phi=-phases.front().members[electron].g-std::log(pure.amounts[electron].moles)-correction;
  else if(fixed)fail();
  else phi=INFINITY;
 }
 for(size_t i=0;i<gas_count;++i){
  if(req.budget)req.budget->checkpoint();
  const auto& atom=phases.front().members[i];
  const auto& a=pure.amounts[i];
  if(i>=gas_count-fixed) {
   if(!(a.moles>0))fail();
   lambda[elements.size()+i-(gas_count-fixed)]=atom.g+std::log(a.moles)+correction-ordered[i]->charge*phi;
   continue;
  }
  const int charge=ordered[i]->charge;
  if(charge && (!projected || charge!=1 || !std::isfinite(phi)))continue;
  if(a.trace || !(a.moles>=std::numeric_limits<double>::min()))continue;
  const auto it=std::find(atom.a.begin(),atom.a.end(),1.);
  if(it==atom.a.end() || std::count_if(atom.a.begin(),atom.a.end(),[](double x){return x>0;})!=1)continue;
  auto& value=lambda[it-atom.a.begin()];
  if(!charge || !std::isfinite(value))
   value=atom.g+std::log(a.moles)+correction-(charge ? phi : 0.);
 }
 // DEL or FIX of a monatomic gas removes its free partial pressure.
 // Recover the missing potential from the most abundant neutral
 // molecule whose other elemental potentials are already known.
 if(projected)while(!std::isfinite(kernel.norm(lambda))) {
  if(req.budget)req.budget->checkpoint();
  size_t missing=lambda.size();
  double largest=0,estimate=0;
  for(size_t i=0;i<gas_count-fixed;++i) {
   const auto& amount=pure.amounts[i];
   if(ordered[i]->charge || amount.trace || !(amount.moles>largest))continue;
   const auto& gas=phases.front().members[i];
   size_t unknown=lambda.size();
   double value=gas.g+std::log(amount.moles)+correction;
   for(size_t j=0;j<elements.size();++j)if(gas.a[j]) {
    if(std::isfinite(lambda[j]))value-=gas.a[j]*lambda[j];
    else if(unknown==lambda.size())unknown=j;
    else {unknown=lambda.size();break;}
   }
   if(unknown==lambda.size() || !std::isfinite(value/gas.a[unknown]))continue;
   missing=unknown;
   estimate=value/gas.a[unknown];
   largest=amount.moles;
  }
  if(missing==lambda.size())fail();
  lambda[missing]=estimate;
 }
 if(!std::isfinite(kernel.norm(lambda)))fail();
 if(req.volume_m3) {
  unsigned iterations=0;
  n[0]=pure.pressure_Pa * *req.volume_m3 / (gas_constant*req.temperature_K);
  if(auto result=refine_solution(kernel,req,phases,b,n,lambda,scale,iterations))return *result;
  fail();
 }
 std::vector<size_t> active;
 for(size_t k=0;k<n.size();++k)if(n[k]>0){
  n[k]/=scale;
  if(!std::isfinite(n[k]) || !(n[k]>=std::numeric_limits<double>::min()))fail();
  active.push_back(k);
 }
 if(core.size()>3 || projected) {
  Request free=req;
  if(fixed) {
   if(!remaining)fail();
   free.element_moles=*remaining;
  }
  const MXBalanceProjection projection{free,elements,ordered,pinned_feed,fixed};
  // The neutral pure-phase seed can favor the wrong end of a
  // binary solution coexisting with a more abundant compound.
  // Equilibrate the vapor over the compound first. The stability
  // test brings the solution back if either component requires it.
  if(projected && !paired && !previous) {
   const auto solution=std::find_if(active.begin(),active.end(),[&](size_t k){
    return k && phases[k].members.size()>1;
   });
   if(solution!=active.end() && std::any_of(active.begin(),active.end(),[&](size_t k){
       return k && phases[k].members.size()==1 && n[k]>n[*solution];
   })) {
    auto reduced=active;
    reduced.erase(reduced.begin()+(solution-active.begin()));
    try {return kernel.solve_active(phases,b,scale,lambda,n,std::move(reduced),0,true,&projection);}
    catch(const std::runtime_error&) {
     // This was an optional seed. Let the original set of phases
     // try to converge unless the shared budget is exhausted.
     if(req.budget)req.budget->checkpoint();
    }
   }
  }
  return kernel.solve_active(phases,b,scale,std::move(lambda),std::move(n),std::move(active),0,true,&projection);
 }
 return kernel.solve_active(phases,b,scale,std::move(lambda),std::move(n),std::move(active),0,true);
}

// Shared by the neutral and charge-balanced kernels. Only the gas
// partition differs. Recompute the final state with the original costs.
template<class Kernel,class Phases>
typename Kernel::KernelResult saturated_binary(
        Kernel& kernel,Phases& phases,const std::vector<double>& inventory,
        const Request& req,const std::vector<int>& active_elements,
        const std::vector<const Species*>& ordered,std::vector<int>& core,bool allow_projection){
 using V=std::vector<double>;
 const bool pair_tv=req.volume_m3 && active_elements.size()==2;
 if((active_elements.size()<3 && !pair_tv) || (req.volume_m3 && !(*req.volume_m3>0)))throw TPSingularError("singular");
 const double scale=*std::max_element(inventory.begin(),inventory.end());
 V b=inventory;
 for(auto& n:b){n/=scale;if(!(n>1e-12))throw TPSingularError("singular");}
 if(req.volume_m3 && active_elements.size()==3 && phases.size()==3 &&
    phases[1].members.size()==2 && phases[2].members.size()==2){
  // At small V, adjacent representable pressures can straddle the
  // requested gas volume. Refine both solutions with V held fixed.
  V lambda,n;
  std::vector<size_t> active;
  if(start_paired_solutions(kernel,phases,inventory,scale,lambda,n,active)){
   const auto gas=kernel.eval(phases.front(),lambda);
   n[0]=std::exp(gas.logz+std::log(*req.volume_m3)+std::log(standard_pressure)
                 -std::log(gas_constant)-std::log(req.temperature_K));
   n[1]*=scale;
   n[2]*=scale;
   unsigned iterations=0;
   if(auto solution=refine_solution(kernel,req,phases,b,n,lambda,scale,iterations))return *solution;
  }
  // The other solution may have disappeared. Try the remaining pair
  // with the inactive solution checked against the original partition.
 }
 const size_t gas_count=phases.front().members.size();
 std::vector<const Species*> gas(ordered.begin(),ordered.begin()+gas_count);
 std::vector<const Species*> solid(ordered.begin()+gas_count,ordered.end());
 V gas_g,solid_g;
 std::vector<size_t> groups;
 size_t first=solid.size(),other=solid.size();
 for(const auto& sp:phases.front().members)gas_g.push_back(sp.g);
 for(size_t k=1;k<phases.size();++k){
  if(req.budget)req.budget->checkpoint();
  if(phases[k].members.size()!=1){
   if(other!=solid.size() || phases[k].members.size()!=2)throw TPSingularError("singular");
   if(first==solid.size())first=groups.size();
   else other=groups.size();
  }
  for(const auto& sp:phases[k].members){groups.push_back(k);solid_g.push_back(sp.g);}
 }
 if(first==solid.size())throw TPSingularError("singular");
 if(pair_tv) {
  // Two independent component formulas determine both potentials at
  // fixed activity. Absolute vapor amounts then follow from the volume.
  if(!gas_count || !independent_condensates({solid[first],solid[first+1]},req.element_moles))throw TPSingularError("singular");
 } else core=coupled_phase_elements(req,active_elements,{gas,gas_g},{solid,solid_g});
 if(other!=solid.size()) {
  // For a metal pair and its salts, the salt pair alone spans feeds
  // with no excess metal. The metal solution still participates in
  // the final stability test, including when there is no gas.
  if(core.size()!=3 || phases.size()!=3)throw TPSingularError("singular");
  const auto covers_core=[&](size_t k){
   return std::all_of(core.begin(),core.end(),[&](int e){
    return solid[k]->atoms[e]>0 || solid[k+1]->atoms[e]>0;
   });
  };
  if(covers_core(first)==covers_core(other))throw TPSingularError("singular");
  if(covers_core(other))std::swap(first,other);
 }
 if(!pair_tv && core.size()!=3){
  if(!allow_projection || req.volume_m3 || active_elements.size()<4)throw TPSingularError("singular");
  auto seed=projected_solution_seed(req,active_elements,core.size(),{gas,gas_g},{solid,solid_g},groups,scale);
  if(!seed)throw TPSingularError("singular");
  return kernel.projected(phases,b,scale,*seed);
 }
 const PhaseCandidates gases{gas,gas_g};
 // At fixed V a pair of independent condensates already spans the
 // two balances. DEL or FIX can leave only molecular vapor. A carrier
 // start still relies on the monatomic gases of the active elements.
 if(!pair_tv)for(size_t e=0;e<active_elements.size();++e){
  if(req.budget)req.budget->checkpoint();
  if(std::none_of(gases.species.begin(),gases.species.end(),[&](const Species* gas){
      return !gas->charge && gas->atoms[active_elements[e]]==1 &&
             std::count_if(gas->atoms.begin(),gas->atoms.end(),[](double n){return n>0;})==1;
     }))throw TPSingularError("singular");
 }
 // At fixed composition the two chemical potentials equal those of two
 // pure phases shifted by log(x_i). Solve the scalar consistency equation
 // in log(n1/n2), using the unshifted data for certification.
 double ratio=active_elements.size()==3 && !req.volume_m3 ?
              feed_log_ratio(req,active_elements,*solid[first],*solid[first+1]) : 0;
 double last_ratio=0,last_error=0;
 double lo=-INFINITY,hi=INFINITY;
 unsigned iterations=0;
 V shifted=solid_g;
 for(int attempt=0;attempt<32 && iterations<12000;++attempt){
  if(req.budget)req.budget->checkpoint();
  const double tail=std::log1p(std::exp(-std::abs(ratio)));
  shifted[first]=solid_g[first]+std::min(0.,ratio)-tail;
  shifted[first+1]=solid_g[first+1]-std::max(0.,ratio)-tail;
  const auto limit=std::min(1000u,12000-iterations);
  auto state=pair_tv ? binary_saturation(req,active_elements,gases,{solid,shifted},limit)
                     : ternary_saturation(req,active_elements,gases,{solid,shifted},limit,false,first);
  if(!state)break;
  iterations+=state->iterations;
  V n(phases.size());
  n[0]=std::exp(state->log_gas_moles);
  double left=0,right=0;
  std::vector<const Species*> present;
  for(const auto& [j,amount]:state->solids){
   if(j==first)left=amount;
   if(j==first+1)right=amount;
   n[groups[j]]+=amount;
   present.push_back(solid[j]);
  }
  if(other!=solid.size() && n[groups[other]]!=0)break;
  // A deliberately absent gas was certified on the exact feed
  // projection. A positive vapor lost to underflow is still an error.
  if(!(n[0]>0) && !(state->log_gas_moles==-INFINITY && left>0 && right>0))break;
  const bool absent=left==0 && right==0;
  // If a pure component vanishes, lower its trial activity. A point
  // with only one component can guide the search but cannot certify MX.
  if(!absent && (left==0 || right==0)){
   if(!req.volume_m3 && present.size()==3 && independent_condensates(present,req.element_moles)){
    try {
     if(auto solution=refine_solution(kernel,req,phases,b,n,state->potentials,scale,iterations))return *solution;
    } catch(const std::runtime_error&){ /* Continue the scalar search. */ }
   }
   if(left==0)hi=ratio;else lo=ratio;
   ratio=std::isfinite(lo) && std::isfinite(hi) ? (lo+hi)*.5 : ratio+(left==0?-2.:2.);
   last_error=0;
   continue;
  }
  // An absent solution has no ratio to match. Its unshifted logz must
  // still pass the strict inactive-phase test below.
  const double residual=absent ? 0. : std::log(left)-std::log(right)-ratio;
  if(!std::isfinite(residual))break;
  if(std::abs(residual)<2e-13){
   // If a member is near depletion the bulk residual alone cannot
   // certify its amount. Fall back to the original pressure search.
   if(pair_tv && std::min(left,right)<=1e-10*scale)break;
   // Full column rank even before grouping the two components is
   // sufficient for uniqueness. No small vapor pivot is needed here.
   if(!independent_condensates(present,req.element_moles))break;
   std::vector<size_t> active;
   V x=state->potentials;
   for(size_t k=0;k<n.size();++k)if(n[k]>0){
    const double normalized=n[k]/scale;
    if(!std::isfinite(normalized) || normalized<std::numeric_limits<double>::min() ||
       !std::isfinite(normalized*scale) || normalized*scale<std::numeric_limits<double>::min())
     throw std::runtime_error("unrepresentable active phase");
    active.push_back(k);
    x.push_back(normalized);
   }
   if(req.volume_m3){
    const double logp=state->log_gas_moles+std::log(gas_constant)+std::log(req.temperature_K)
                      -std::log(*req.volume_m3);
    const double pressure=std::exp(logp);
    if(!(pressure>=std::numeric_limits<double>::min()) || !std::isfinite(pressure))break;
    phases.front().target=logp-std::log(standard_pressure);
   }
   const auto y=kernel.trial(phases,b,active,x);
   if(!(kernel.norm(y.residual)<1e-12))break;
   for(size_t k=0;k<phases.size();++k)
    if(n[k]==0 && !(y.phases[k].logz-phases[k].target < -1e-8))
     throw MXPhaseIndeterminate();
   return kernel.finish(phases,b,active,x,y,scale,iterations);
  }
  double step=residual;
  if(last_error!=0 && last_error!=residual){
   const double secant=residual*(ratio-last_ratio)/(last_error-residual);
   if(secant*residual>0 && std::abs(secant)<std::abs(step))step=secant;
  }
  last_error=residual;last_ratio=ratio;
  if(residual>0)lo=ratio;else hi=ratio;
  ratio+=std::clamp(step,-2.,2.);
  if(ratio<=lo || ratio>=hi)ratio=(lo+hi)*.5;
 }
 throw TPSingularError("singular");
}
} // namespace ethermo::detail
