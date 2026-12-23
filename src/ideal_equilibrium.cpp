#include "ideal_equilibrium.hpp"
#include "condensed_tv.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>
namespace {
using V=std::vector<double>; using M=std::vector<V>;
struct Species { V a; double g; };
struct Phase { std::vector<Species> members; double target=0; bool gas=false; };
struct Eval { double logz; V x, mean; M cov; };
enum class Start { zero, atoms, binary, saturation, singular_recovery };
struct ActiveSetStall final : ethermo::MXActiveSetStall { using MXActiveSetStall::MXActiveSetStall; };
class Kernel {
 const ethermo::CalculationBudget* budget_;
 void checkpoint() const { if(budget_) budget_->checkpoint(); }
 public:
 explicit Kernel(const ethermo::CalculationBudget* b): budget_(b) {}
Eval eval(const Phase& p,const V& lambda) {
 checkpoint();
 const auto m=lambda.size(); V w; double max=-INFINITY;
 for(const auto& s:p.members){ checkpoint(); double v=-s.g;for(size_t i=0;i<m;++i)v+=s.a[i]*lambda[i];w.push_back(v);max=std::max(max,v); }
 double sum=0;for(double v:w)sum+=std::exp(v-max);if(!(sum>0) || !std::isfinite(sum))throw std::runtime_error("invalid normalization");
 Eval r{max+std::log(sum),{},V(m,0),M(m,V(m,0))};
 for(size_t j=0;j<w.size();++j){checkpoint();double x=std::exp(w[j]-max)/sum;if(!std::isfinite(x)||x<std::numeric_limits<double>::min())throw std::runtime_error("unrepresentable fraction");r.x.push_back(x);for(size_t i=0;i<m;++i)r.mean[i]+=x*p.members[j].a[i];}
 for(size_t j=0;j<w.size();++j){checkpoint();for(size_t i=0;i<m;++i)for(size_t k=0;k<m;++k)r.cov[i][k]+=r.x[j]*(p.members[j].a[i]-r.mean[i])*(p.members[j].a[k]-r.mean[k]);}
 return r;
}
double norm(const V& v){double n=0;for(double a:v){if(!std::isfinite(a))return INFINITY;n=std::max(n,std::abs(a));}return n;}
V linear(M a,V b){size_t n=b.size();for(size_t j=0;j<n;++j){checkpoint();size_t k=j;for(size_t i=j+1;i<n;++i)if(std::abs(a[i][j])>std::abs(a[k][j]))k=i;if(std::abs(a[k][j])<1e-14)throw ethermo::TPSingularError("singular");std::swap(a[k],a[j]);std::swap(b[k],b[j]);for(size_t i=j+1;i<n;++i){double f=a[i][j]/a[j][j];for(size_t z=j;z<n;++z)a[i][z]-=f*a[j][z];b[i]-=f*b[j];}} V x(n);for(size_t i=n;i-->0;){double v=b[i];for(size_t j=i+1;j<n;++j)v-=a[i][j]*x[j];x[i]=v/a[i][i];}return x;}
struct Trial{V residual; M jac; std::vector<Eval> phases;};
Trial trial(const std::vector<Phase>& phases,const V& balance,const std::vector<size_t>& active,const V& x){
 size_t m=balance.size(),n=x.size();V lambda(x.begin(),x.begin()+m);Trial r{V(n,0),M(n,V(n,0)),{}};for(auto& p:phases){checkpoint();r.phases.push_back(eval(p,lambda));}
 for(size_t i=0;i<m;++i){r.residual[i]=-1;for(size_t k=0;k<active.size();++k){const auto& e=r.phases[active[k]];double amt=x[m+k];r.residual[i]+=amt*e.mean[i]/balance[i];r.jac[i][m+k]=e.mean[i]/balance[i];for(size_t j=0;j<m;++j)r.jac[i][j]+=amt*e.cov[i][j]/balance[i];}}
 for(size_t k=0;k<active.size();++k){const auto& e=r.phases[active[k]];r.residual[m+k]=e.logz-phases[active[k]].target;for(size_t j=0;j<m;++j)r.jac[m+k][j]=e.mean[j];}return r;
}
struct KernelResult{V amounts; double kkt; unsigned iterations;};
KernelResult finish(const std::vector<Phase>& p,const V& b,const std::vector<size_t>& active,
                    const V& x,const Trial& y,double scale,unsigned iterations){
  const size_t m=b.size();
  const V lambda(x.begin(),x.begin()+m);
  V amounts,recomputed(m,0);double primal=0,dual=0,kkt=norm(y.residual);for(size_t j=0;j<m;++j)dual+=b[j]*lambda[j];
  for(size_t k=0;k<p.size();++k){checkpoint();auto it=std::find(active.begin(),active.end(),k);if(it==active.end())kkt=std::max(kkt,std::max(0.0,y.phases[k].logz-p[k].target));double normalized=it==active.end()?0:x[m+(it-active.begin())];double n=normalized*scale;if(!std::isfinite(n))throw std::runtime_error("phase overflow");
   for(size_t j=0;j<p[k].members.size();++j){double frac=y.phases[k].x[j], amount=n*frac;if(n>0&&(!std::isfinite(amount)||amount<std::numeric_limits<double>::min()))throw std::runtime_error("species amount unrepresentable");amounts.push_back(amount);
    if(normalized>0){const auto& sp=p[k].members[j];double station=sp.g+std::log(frac)+p[k].target;for(size_t i=0;i<m;++i){recomputed[i]+=(amount/scale)*sp.a[i];station-=sp.a[i]*lambda[i];}if(!std::isfinite(station)||std::abs(station)>1e-9)throw std::runtime_error("component KKT failed");kkt=std::max(kkt,std::abs(station));primal+=normalized*frac*(sp.g+std::log(frac)+p[k].target);}}
  }
  for(size_t i=0;i<m;++i)if(!std::isfinite(recomputed[i])||std::abs(recomputed[i]-b[i])>1e-9*b[i])throw std::runtime_error("returned balance failed");
  if(!std::isfinite(primal)||!std::isfinite(dual)||std::abs(primal-dual)>1e-9*(1+std::abs(primal)+std::abs(dual)))throw std::runtime_error("dual gap failed");
  return {amounts,kkt,iterations};
}
// A three-element inventory can sustain a binary solution together
// with two independent pure solids. Treating the two members as pure
// would require four constraints. Instead, use the three saturated
// solids to start Newton with the original solution activity equation.
std::optional<KernelResult> refine_solution(const std::vector<Phase>& phases,const V& b,
                                            const V& n,V x,double scale,unsigned& iterations){
 const size_t m=b.size();
 std::vector<size_t> active;
 for(size_t k=0;k<n.size();++k)if(n[k]>0){
  active.push_back(k);
  x.push_back(n[k]/scale);
 }
 if(active.size()!=4)return {};
 for(int step=0;step<12 && iterations<12000;++step){
  checkpoint();
  for(size_t i=m;i<x.size();++i)
   if(!(x[i]>=std::numeric_limits<double>::min()) || !std::isfinite(x[i]*scale) ||
      x[i]*scale<std::numeric_limits<double>::min())return {};
  ++iterations;
  auto y=trial(phases,b,active,x);
  const double err=norm(y.residual);
  if(!std::isfinite(err))return {};
  if(err<1e-12){
   (void)linear(y.jac,V(x.size(),1));
   for(size_t k=0;k<n.size();++k)
    if(n[k]==0 && !(y.phases[k].logz-phases[k].target < -1e-8))return {};
   return finish(phases,b,active,x,y,scale,iterations);
  }
  V rhs=y.residual;
  for(double& v:rhs)v=-v;
  const auto dx=linear(y.jac,rhs);
  if(!std::isfinite(norm(dx)))return {};
  double alpha=1;
  for(size_t i=m;i<x.size();++i)
   if(dx[i]<0)alpha=std::min(alpha,-.99*x[i]/dx[i]);
  bool accepted=false;
  for(int ls=0;ls<16;++ls){
   V next=x;
   for(size_t i=0;i<next.size();++i)next[i]+=alpha*dx[i];
   if(norm(trial(phases,b,active,next).residual)<err){
    x=std::move(next);accepted=true;break;
   }
   alpha*=.5;
  }
  if(!accepted)return {};
 }
 return {};
}
// A singular gas-only start can conceal a stable binary solution.
KernelResult saturated(const std::vector<Phase>& phases,const V& inventory,
                       const ethermo::Request& req,const std::vector<int>& elements,
                       const std::vector<const ethermo::Species*>& ordered,
                       std::vector<int>& core,bool allow_projection) {
 using namespace ethermo::detail;
 const size_t gas_count=phases.front().members.size();
 std::vector<const ethermo::Species*> gas(ordered.begin(),ordered.begin()+gas_count);
 std::vector<const ethermo::Species*> solid(ordered.begin()+gas_count,ordered.end());
 V gas_g,solid_g;
 std::vector<size_t> groups;
 size_t first=solid.size();
 for(const auto& sp:phases.front().members)gas_g.push_back(sp.g);
 for(size_t k=1;k<phases.size();++k){
  checkpoint();
  if(phases[k].members.size()!=1){
   if(first!=solid.size() || phases[k].members.size()!=2)throw ethermo::TPSingularError("singular");
   first=groups.size();
  }
  for(const auto& sp:phases[k].members){groups.push_back(k);solid_g.push_back(sp.g);}
 }
 if(first==solid.size() || elements.size()<4)throw ethermo::TPSingularError("singular");
 core=coupled_phase_elements(req,elements,{gas,gas_g},{solid,solid_g});
 const double scale=*std::max_element(inventory.begin(),inventory.end());
 V b=inventory;
 for(auto& n:b){n/=scale;if(!(n>1e-12))throw ethermo::TPSingularError("singular");}
 if(core.size()!=3){
  if(!allow_projection)throw ethermo::TPSingularError("singular");
  auto seed=projected_solution_seed(req,elements,core.size(),{gas,gas_g},{solid,solid_g},groups,scale);
  if(!seed)throw ethermo::TPSingularError("singular");
  try{
   return solve_active(phases,b,scale,seed->potentials,seed->phase_amounts,seed->active,seed->iterations);
  }catch(const ActiveSetStall&){
   if(seed->active.size()<=1)throw;
   checkpoint();
   // The projected seed can activate a carbonate too early. Keep the
   // potentials and let the stability test select condensates again.
   std::fill(seed->phase_amounts.begin()+1,seed->phase_amounts.end(),0.);
   return solve_active(phases,b,scale,std::move(seed->potentials),std::move(seed->phase_amounts),
                       {0},seed->iterations);
  }
 }
 // Independent monatomic gases determine every potential. A carrier
 // outside all solids makes the gas independent of the solid amounts.
 for(size_t e=0;e<elements.size();++e){
  checkpoint();
  if(std::none_of(phases[0].members.begin(),phases[0].members.end(),[e](const Species& sp){
      return sp.a[e]==1 && std::count_if(sp.a.begin(),sp.a.end(),[](double n){return n>0;})==1;
     }))throw ethermo::TPSingularError("singular");
 }
 // At fixed composition the two chemical potentials equal those of two
 // pure phases shifted by log(x_i). Solve the scalar consistency equation
 // in log(n1/n2), using the unshifted data for certification.
 double ratio=0,last_ratio=0,last_error=0;
 double lo=-INFINITY,hi=INFINITY;
 unsigned iterations=0;
 V shifted=solid_g;
 for(int attempt=0;attempt<32 && iterations<12000;++attempt){
  checkpoint();
  const double tail=std::log1p(std::exp(-std::abs(ratio)));
  shifted[first]=solid_g[first]+std::min(0.,ratio)-tail;
  shifted[first+1]=solid_g[first+1]-std::max(0.,ratio)-tail;
  auto state=ternary_saturation(req,elements,{gas,gas_g},{solid,shifted},std::min(1000u,12000-iterations));
  if(!state)break;
  iterations+=state->iterations;
  V n(phases.size());
  n[0]=std::exp(state->log_gas_moles);
  double left=0,right=0;
  std::vector<const ethermo::Species*> present;
  for(const auto& [j,amount]:state->solids){
   if(j==first)left=amount;
   if(j==first+1)right=amount;
   n[groups[j]]+=amount;
   present.push_back(solid[j]);
  }
  if(!(n[0]>0))break;
  const bool absent=left==0 && right==0;
  // If a pure component vanishes, lower its trial activity. A point
  // with only one component can guide the search but cannot certify MX.
  if(!absent && (left==0 || right==0)){
   if(present.size()==3 && independent_condensates(present,req.element_moles)){
    try {
     if(auto solution=refine_solution(phases,b,n,state->potentials,scale,iterations))return *solution;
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
   const auto y=trial(phases,b,active,x);
   if(!(norm(y.residual)<1e-12))break;
   for(size_t k=1;k<phases.size();++k)
    if(n[k]==0 && !(y.phases[k].logz-phases[k].target < -1e-8))
     throw ethermo::MXPhaseIndeterminate();
   return finish(phases,b,active,x,y,scale,iterations);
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
 throw ethermo::TPSingularError("singular");
}
KernelResult solve(const std::vector<Phase>& p,V b,Start start){
 // Phase I: nonnegative coordinate descent on individually scaled balances.
 // Failure is always numerical/unknown, never a proof of infeasibility.
 double scale=*std::max_element(b.begin(),b.end());
 if(!std::isfinite(scale)||!(scale>0)||p.empty())throw std::runtime_error("invalid inventory");
 for(double& x:b){x/=scale;if(!(x>1e-12))throw std::runtime_error("inventory outside numerical range");}
 const size_t m=b.size(); struct Col {size_t phase; V v;}; std::vector<Col> cols;
 for(size_t k=0;k<p.size();++k)for(const auto& sp:p[k].members){checkpoint();if(sp.a.size()!=m)throw std::runtime_error("composition dimensions");V v(m);for(size_t i=0;i<m;++i){if(!std::isfinite(sp.a[i])||sp.a[i]<0)throw std::runtime_error("invalid composition");v[i]=sp.a[i]/b[i];}cols.push_back({k,v});}
 V z(cols.size(),0), residual(m,-1);
 for(size_t sweep=0;sweep<50000 && norm(residual)>1e-10;++sweep){checkpoint();bool changed=false;
  for(size_t c=0;c<cols.size();++c){checkpoint();double den=0,dot=0;for(size_t i=0;i<m;++i){den+=cols[c].v[i]*cols[c].v[i];dot+=cols[c].v[i]*residual[i];}if(!(den>0))continue;
   double next=std::max(0.0,z[c]-dot/den), d=next-z[c];if(d!=0){for(size_t i=0;i<m;++i)residual[i]+=d*cols[c].v[i];z[c]=next;changed=true;}}
  if(!changed)break;
 }
 if(norm(residual)>1e-9)throw std::runtime_error("Phase I did not establish feasible balance");
 V phase_n(p.size(),0);for(size_t c=0;c<cols.size();++c)phase_n[cols[c].phase]+=z[c];
 std::vector<size_t> active;for(size_t k=0;k<p.size();++k)if(phase_n[k]>1e-12)active.push_back(k);
 if(active.empty()||active.size()>m)throw std::runtime_error("Phase I active rank unresolved");
 V lambda(m,0);
 if(start==Start::atoms){
  if(active.size()!=1 || active.front()!=0)throw ethermo::TPSingularError("singular");
  // At zero potentials a refractory metal can be absent to working
  // precision in the initial gas Jacobian. Seed each atom at the partial
  // pressure of a monatomic feed. All molecules remain in every trial.
  double total=0;for(double amount:b)total+=amount;
  std::fill(lambda.begin(),lambda.end(),std::numeric_limits<double>::infinity());
  for(const auto& gas:p.front().members){
   checkpoint();
   const auto atom=std::find(gas.a.begin(),gas.a.end(),1.);
   if(atom==gas.a.end() || std::count_if(gas.a.begin(),gas.a.end(),[](double n){return n>0;})!=1)continue;
   const auto e=atom-gas.a.begin();
   lambda[e]=std::min(lambda[e],gas.g+p.front().target+std::log(b[e]/total));
  }
  if(!std::isfinite(norm(lambda)))throw ethermo::TPSingularError("singular");
  phase_n[0]=total;
 }else if(start==Start::binary){
  // A strongly bound dimer can overwhelm the atomic gas seed. Start
  // with both metals in the solution and the carrier at full pressure.
  // Every vapor species still enters the Newton equations and KKT test.
  const auto element=[](const Species& sp){
   auto positive=[](double n){return n>0;};
   if(std::count_if(sp.a.begin(),sp.a.end(),positive)!=1)throw ethermo::TPSingularError("singular");
   return size_t(std::find_if(sp.a.begin(),sp.a.end(),positive)-sp.a.begin());
  };
  const auto& left=p[1].members[0];
  const auto& right=p[1].members[1];
  const auto i=element(left),j=element(right);
  if(i==j || left.a[i]!=1 || right.a[j]!=1)throw ethermo::TPSingularError("singular");
  size_t carrier=m;
  std::fill(lambda.begin(),lambda.end(),INFINITY);
  for(const auto& gas:p[0].members){
   checkpoint();
   const auto e=element(gas);
   if(gas.a[e]==2 && (e==i || e==j))continue;
   if(gas.a[e]!=1 || std::isfinite(lambda[e]))throw ethermo::TPSingularError("singular");
   if(e!=i && e!=j)carrier=e;
   lambda[e]=gas.g+p[0].target;
  }
  if(carrier==m || !std::isfinite(norm(lambda)))throw ethermo::TPSingularError("singular");
  active={0,1};
  phase_n={b[carrier],b[i]+b[j]};
  lambda[i]=left.g+std::log(b[i]/phase_n[1]);
  lambda[j]=right.g+std::log(b[j]/phase_n[1]);
 }
 try {return solve_active(p,b,scale,std::move(lambda),std::move(phase_n),std::move(active),0);}
 catch(const ethermo::TPSingularError&){
  if(start!=Start::zero || !p.front().gas ||
     !ethermo::detail::start_condensed_binary(*this,p,b,lambda,phase_n,active))throw;
  return solve_active(p,b,scale,std::move(lambda),std::move(phase_n),std::move(active),0);
 }
}
KernelResult solve_active(const std::vector<Phase>& p,const V& b,double scale,V lambda,
                          V phase_n,std::vector<size_t> active,unsigned iterations,bool volume_start=false){
 const size_t m=b.size();
 bool restarted=false;
 std::vector<std::vector<size_t>> history;
 for(int outer=0;outer<500;++outer){checkpoint();
  std::sort(active.begin(),active.end());
  if(std::find(history.begin(),history.end(),active)!=history.end()){
   if(restarted || !p.front().gas || !ethermo::detail::start_condensed_binary(*this,p,b,lambda,phase_n,active))
    throw ActiveSetStall("active-set cycle or unresolved progress");
   restarted=true;
   history.clear();
  }
  history.push_back(active);
  V x(m+active.size(),0);
  for(size_t i=0;i<m;++i)x[i]=lambda[i];
  for(size_t k=0;k<active.size();++k){
   const auto n=phase_n[active[k]];
   x[m+k]=volume_start && outer==0 ? n : std::max(n,1e-6);
  }
  bool success=false, remove=false;size_t remove_k=0;
  for(int iter=0;iter<200;++iter){checkpoint();++iterations;auto y=trial(p,b,active,x);double old=norm(y.residual);if(old<1e-12){success=true;break;}
   V rhs=y.residual;for(double& v:rhs)v=-v;V dx=linear(y.jac,rhs);double cap=norm(dx), step=cap>5?5/cap:1;
   double boundary=INFINITY;size_t at=0;for(size_t k=0;k<active.size();++k)if(dx[m+k]<0 && -x[m+k]/dx[m+k]<boundary){boundary=-x[m+k]/dx[m+k];at=k;}
   if(boundary<1e-8){remove=true;remove_k=at;break;}
   if(boundary<INFINITY)step=std::min(step,.995*boundary);bool accept=false;
   for(int ls=0;ls<40;++ls){checkpoint();V xx=x;for(size_t i=0;i<x.size();++i)xx[i]+=step*dx[i];try{if(norm(trial(p,b,active,xx).residual)<old*(1-1e-4*step)){x=xx;accept=true;break;}}catch(const std::runtime_error&){}step*=.5;}
   if(!accept)throw ActiveSetStall("active Newton line search failed");
  }
  for(size_t i=0;i<m;++i)lambda[i]=x[i];for(size_t k=0;k<active.size();++k)phase_n[active[k]]=x[m+k];
  if(remove){phase_n[active[remove_k]]=0;active.erase(active.begin()+remove_k);if(active.empty())throw std::runtime_error("empty active set");continue;}
  if(!success)throw ethermo::MXActiveSetStall("active Newton iteration limit");
  auto y=trial(p,b,active,x);(void)linear(y.jac,V(x.size(),1));size_t worst=p.size();double violation=1e-9;bool ambiguous=false;
  for(size_t k=0;k<p.size();++k)if(std::find(active.begin(),active.end(),k)==active.end()){checkpoint();double f=y.phases[k].logz-p[k].target;if(f>violation){violation=f;worst=k;}else if(f>=-1e-8 && f<=1e-9)ambiguous=true;}
  if(worst!=p.size()){
   // Try every single replacement; retain independent phase gradients and
   // prefer one whose present mean compositions admit nonnegative balances.
   // The means of solutions may change later, so this is a pivot heuristic,
   // not a feasibility proof. Full KKT validation remains mandatory.
   if(active.size()>=m){
    size_t chosen=active.size();double best=INFINITY;V best_n;std::vector<size_t> best_candidate;
    for(size_t victim=0;victim<active.size();++victim){checkpoint();
     std::vector<size_t> candidate=active;candidate[victim]=worst;size_t n=candidate.size();
     M gram(n,V(n));V rhs(n),amounts;
     for(size_t j=0;j<n;++j)for(size_t i=0;i<m;++i){
      double col=y.phases[candidate[j]].mean[i]/b[i];rhs[j]+=col;
      for(size_t k=0;k<n;++k)gram[j][k]+=col*y.phases[candidate[k]].mean[i]/b[i];
     }
     try {amounts=linear(gram,rhs);}catch(const std::runtime_error&){continue;}
     double err=0,neg=0;for(double amount:amounts){if(!std::isfinite(amount)){neg=INFINITY;break;}neg+=std::max(0.0,-amount);}
     for(size_t i=0;i<m;++i){double value=-1;for(size_t k=0;k<n;++k)value+=amounts[k]*y.phases[candidate[k]].mean[i]/b[i];err=std::max(err,std::abs(value));}
     double score=neg+err;if(std::isfinite(score)&&score<best){best=score;chosen=victim;best_n=amounts;best_candidate=candidate;}
    }
    if(chosen==active.size())throw std::runtime_error("no independent phase pivot");
    phase_n[active[chosen]]=0;active=best_candidate;
    for(size_t k=0;k<active.size();++k)phase_n[active[k]]=std::max(best_n[k],1e-6);
    continue;
   }
   phase_n[worst]=1e-5;active.push_back(worst);continue;
  }
  if(ambiguous)throw ethermo::MXPhaseIndeterminate();
  return finish(p,b,active,x,y,scale,iterations);
 }
 throw ethermo::MXActiveSetStall("active-set iteration limit");
}

};

} // namespace
namespace ethermo {
static IdealTPResult solve_ideal_tp_once(const IdealTPRequest& request,const std::vector<Species>& data,Start start,
                                        const detail::BinaryVolumeStart* seed=nullptr) {
 const auto checkpoint=[&](){if(request.budget)request.budget->checkpoint();}; checkpoint();
 if(!std::isfinite(request.temperature_K)||request.temperature_K<=0 || !std::isfinite(request.pressure_Pa)||request.pressure_Pa<=0) throw std::invalid_argument("Invalid ideal TP temperature or pressure");
 std::vector<int> active_elements; V inventory;
 for(size_t e=0;e<element_count;++e){double b=request.element_moles[e];if(!std::isfinite(b)||b<0)throw std::invalid_argument("Invalid element balance");if(b>0){active_elements.push_back(static_cast<int>(e));inventory.push_back(b);}}
 if(active_elements.empty() || request.condensed_groups.size()>(request.gas_species.empty()?200u:199u))throw std::invalid_argument("Invalid ideal TP phase count or inventory");
 std::vector<Phase> phases;std::vector<const Species*> ordered;std::vector<size_t> group_indices;std::set<std::string> seen;
 auto add_group=[&](const std::vector<std::string>& names,size_t index,bool gas){
  checkpoint();if(names.empty()||names.size()>(gas?512u:100u))throw std::invalid_argument("Invalid ideal phase size");Phase phase;phase.gas=gas;phase.target=gas?std::log(request.pressure_Pa)-std::log(standard_pressure):0;
  for(const auto& name:names){checkpoint();if(!seen.insert(name).second)throw std::invalid_argument("Duplicate ideal phase species: "+name);
   const auto& s=find_species(data,name);if(s.charge || s.condensed==gas)throw std::invalid_argument("Invalid ideal phase species: "+name);
   V a;bool has=false;for(size_t e=0;e<element_count;++e){double v=s.atoms[e];if(!std::isfinite(v)||v<0 || (v>0&&request.element_moles[e]==0))throw std::invalid_argument("Invalid or incompatible species composition: "+name);has|=v>0;}
   if(!has)throw std::invalid_argument("Species has no element composition: "+name);
   for(size_t e:active_elements)a.push_back(s.atoms[e]);phase.members.push_back({std::move(a),nasa_properties(s,request.temperature_K).g_rt});ordered.push_back(&s);group_indices.push_back(index);
  }phases.push_back(std::move(phase));
 };
 if(!request.gas_species.empty())add_group(request.gas_species,0,true);
 for(size_t i=0;i<request.condensed_groups.size();++i)add_group(request.condensed_groups[i],i+1,false);
 if(phases.empty())throw std::invalid_argument("No ideal phases");
 Kernel kernel(request.budget);
 std::vector<int> core;
 Request req{request.temperature_K,request.pressure_Pa,request.element_moles,{}};
 req.budget=request.budget;
 const bool restart=start==Start::saturation || start==Start::singular_recovery;
 if(seed && request.gas_species.empty())throw TPNumericalError("Missing gas in binary volume start");
 auto solved=seed ? detail::retry_binary_volume(kernel,phases,inventory,*seed) : restart ?
    kernel.saturated(phases,inventory,req,active_elements,ordered,core,start==Start::singular_recovery) :
    kernel.solve(phases,inventory,start);
 IdealTPResult out;out.phase_indices=std::move(group_indices);
 out.result.temperature_K=request.temperature_K;out.result.pressure_Pa=request.pressure_Pa;out.result.input_element_moles=request.element_moles;out.result.max_kkt_residual=solved.kkt;out.result.iterations=solved.iterations;
 double gas_n=0;std::vector<double> group_n(request.condensed_groups.size()+1,0);
 for(size_t i=0;i<ordered.size();++i){checkpoint();double n=solved.amounts[i];if(!std::isfinite(n)||n<0)throw TPNumericalError("Invalid ideal species amount");out.result.amounts.push_back({ordered[i]->name,ordered[i]->condensed,n,0});group_n[out.phase_indices[i]]+=n;if(!std::isfinite(group_n[out.phase_indices[i]]))throw TPNumericalError("Ideal phase amount overflow");}
 gas_n=group_n[0];auto& prop=out.result.properties;
 for(size_t i=0;i<ordered.size();++i){checkpoint();double n=solved.amounts[i];if(n==0)continue;double total=group_n[out.phase_indices[i]];double fraction=n/total;
  if(!std::isfinite(fraction)||fraction<std::numeric_limits<double>::min())throw TPNumericalError("Ideal mixture fraction is unrepresentable");
  const auto q=nasa_properties(*ordered[i],request.temperature_K);double correction=std::log(fraction);
  if(out.phase_indices[i]==0)correction+=std::log(request.pressure_Pa)-std::log(standard_pressure);
  prop.enthalpy_J+=n*q.h_J_mol;prop.entropy_J_per_K+=n*(q.s_J_mol_K-gas_constant*correction);prop.frozen_heat_capacity_J_per_K+=n*q.cp_J_mol_K;
 }
 prop.gibbs_energy_J=prop.enthalpy_J-request.temperature_K*prop.entropy_J_per_K;
 if(gas_n==0) prop.ideal_gas_volume_m3=0;
 else {
  // Computing n/P first can underflow even if multiplication by R*T would
  // yield an ordinary representable volume. Check the final scale instead.
  const double log_volume=std::log(gas_n)+std::log(gas_constant)+std::log(request.temperature_K)-std::log(request.pressure_Pa);
  if(!std::isfinite(log_volume) || log_volume<std::log(std::numeric_limits<double>::min()) ||
     log_volume>std::log(std::numeric_limits<double>::max()))
   throw TPNumericalError("Ideal gas volume is not representable");
  prop.ideal_gas_volume_m3=std::exp(log_volume);
  if(!std::isfinite(prop.ideal_gas_volume_m3) || prop.ideal_gas_volume_m3<std::numeric_limits<double>::min())
   throw TPNumericalError("Ideal gas volume is not representable");
 }
 for(size_t e=0;e<element_count;++e){double sum=0;for(size_t i=0;i<ordered.size();++i){checkpoint();sum+=solved.amounts[i]*ordered[i]->atoms[e];}out.result.element_residuals_mol[e]=sum-request.element_moles[e];double tolerance=request.element_moles[e]>0?1e-9*request.element_moles[e]:0;if(!std::isfinite(sum)||std::abs(out.result.element_residuals_mol[e])>tolerance)throw TPNumericalError("Ideal TP balance verification failed");}
 if(!std::isfinite(prop.enthalpy_J)||!std::isfinite(prop.entropy_J_per_K)||!std::isfinite(prop.gibbs_energy_J)||!std::isfinite(prop.frozen_heat_capacity_J_per_K)||!std::isfinite(prop.ideal_gas_volume_m3))throw TPNumericalError("Ideal TP properties not representable");
 // A Newton solve can meet the bulk tolerance while dropping an entire
 // trace phase. Verify the projection on the reported amounts, including
 // when the first two starts appeared to converge without a retry.
 if(restart){
  if(core.size()==3)detail::verify_solution_traces(req,core,ordered,out.result);
 }else if(active_elements.size()>=4 && !request.gas_species.empty() &&
         std::count_if(request.condensed_groups.begin(),request.condensed_groups.end(),
                       [](const auto& g){return g.size()>1;})==1 &&
         std::any_of(request.condensed_groups.begin(),request.condensed_groups.end(),
                     [](const auto& g){return g.size()==2;})){
  const auto split=ordered.begin()+request.gas_species.size();
  std::vector<const Species*> gases(ordered.begin(),split),solids(split,ordered.end());
  core=detail::coupled_phase_elements(req,active_elements,{gases,{}},{solids,{}});
  if(core.size()==3){
   try{detail::verify_solution_traces(req,core,ordered,out.result);}
   catch(const TPNumericalError&){throw ActiveSetStall("MX trace balance failed verification");}
  }
 }
 checkpoint();return out;
}
bool detail::stable_without_binary(const Result& state,std::size_t offset,
        const std::vector<Species>& data,const CalculationBudget* budget) {
    // The pure solver already verified the gas, charge and material balances.
    // Recover element potentials from neutral atomic gases to recheck all
    // condensed phases with the stricter MX stability margin.
    const auto& amounts=state.amounts;
    if(offset>=amounts.size() || amounts.size()-offset<2 || !(state.pressure_Pa>0))return false;
    double gas_moles=0;
    for(const auto& a:amounts)if(!a.condensed)gas_moles+=a.moles;
    if(!(gas_moles>0) || !std::isfinite(gas_moles))return false;
    const double correction=std::log(state.pressure_Pa)-std::log(standard_pressure)-std::log(gas_moles);
    ElementVector lambda{};
    std::array<bool,element_count> known{},coupled{};
    for(const auto& a:amounts) {
        if(budget)budget->checkpoint();
        if(a.condensed || a.charge || a.trace || !(a.moles>=std::numeric_limits<double>::min()))continue;
        const auto& gas=find_species(data,a.name);
        const auto it=std::find(gas.atoms.begin(),gas.atoms.end(),1.);
        if(it==gas.atoms.end() || std::count_if(gas.atoms.begin(),gas.atoms.end(),[](double x){return x!=0;})!=1)continue;
        const auto e=it-gas.atoms.begin();
        lambda[e]=nasa_properties(gas,state.temperature_K).g_rt+std::log(a.moles)+correction;
        known[e]=true;
    }
    double sum=0;
    for(size_t i=0;i<amounts.size();++i) {
        if(budget)budget->checkpoint();
        const auto& a=amounts[i];
        const bool member=i==offset || i==offset+1;
        if(!a.condensed) {
            if(member)return false;
            continue;
        }
        if(a.charge || a.trace || !(a.moles>=0))return false;
        const auto& phase=find_species(data,a.name);
        double log_activity=-nasa_properties(phase,state.temperature_K).g_rt;
        for(size_t e=0;e<element_count;++e)if(phase.atoms[e]!=0) {
            if(!known[e])return false;
            coupled[e]=true;
            log_activity+=phase.atoms[e]*lambda[e];
        }
        if(!std::isfinite(log_activity))return false;
        if(member) {
            if(a.moles!=0 || log_activity>=0)return false;
            sum+=std::exp(log_activity);
        } else if(a.moles>0 ? std::abs(log_activity)>1e-9 : log_activity>=-1e-8)return false;
    }
    // Smaller cores have their own trace projection in solve_ideal_tp.
    return std::count(coupled.begin(),coupled.end(),true)>3 && sum<std::exp(-1e-8);
}
IdealTPResult detail::retry_ideal_tp(const IdealTPRequest& request,const std::vector<Species>& data,
                                     const BinaryVolumeStart& seed) {
 return solve_ideal_tp_once(request,data,Start::zero,&seed);
}
IdealTPResult solve_ideal_tp(const IdealTPRequest& request,const std::vector<Species>& data) {
 try{return solve_ideal_tp_once(request,data,Start::zero);}
 catch(const ActiveSetStall&){
  if(request.gas_species.empty() || std::none_of(request.condensed_groups.begin(),request.condensed_groups.end(),
     [](const auto& group){return group.size()==2;}))throw;
  try{return solve_ideal_tp_once(request,data,Start::saturation);}
  catch(const std::runtime_error&){ /* Keep the original progress diagnostic. */ }
  throw;
 }
 catch(const TPSingularError&){
  if(request.gas_species.empty() || std::none_of(request.condensed_groups.begin(),request.condensed_groups.end(),
     [](const auto& group){return group.size()>1;}))throw;
  const bool binary=request.condensed_groups.size()==1 && request.condensed_groups.front().size()==2 &&
    std::count_if(request.element_moles.begin(),request.element_moles.end(),[](double n){return n>0;})==3;
  for(auto start:{Start::atoms,binary ? Start::binary : Start::singular_recovery}){
   try{return solve_ideal_tp_once(request,data,start);}
   catch(const std::runtime_error&){ /* Preserve the original failure if verification fails. */ }
  }
  throw;
 }
}
} // namespace ethermo
