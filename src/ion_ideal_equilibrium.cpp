#include "ion_ideal_equilibrium.hpp"
#include "fixed_charge_check.hpp"
#include "mx_saturation.hpp"
#include "mx_closed_phases.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace ethermo {
namespace {
void check(const CalculationBudget* b) { if(b)b->checkpoint(); }
double logadd(double a,double b) {
    if(!std::isfinite(a))return b;
    if(!std::isfinite(b))return a;
    const double hi=std::max(a,b),lo=std::min(a,b);
    return hi+std::log1p(std::exp(lo-hi));
}
struct GasPartition {
    double potential,log_z;
    std::pair<double,double> charge_logs;
    std::vector<double> weights;
};
GasPartition gas_partition(const std::vector<IonGasMember>& members,
                           const std::vector<double>& potentials,
                           const CalculationBudget* budget) {
    check(budget);
    if(members.empty()||potentials.empty())throw std::invalid_argument("empty gas or potentials");
    const size_t m=potentials.size();
    std::vector<double> base;bool pos=false,neg=false;
    base.reserve(members.size());
    struct Ion { double base,charge,log_charge; };
    std::vector<Ion> ions;
    ions.reserve(members.size());
    for(const auto& s:members) {
        check(budget);
        if(s.atoms.size()!=m||!std::isfinite(s.g_rt))throw std::invalid_argument("invalid gas member");
        double w=-s.g_rt;
        for(size_t i=0;i<m;++i) {
            if(!std::isfinite(potentials[i])||!std::isfinite(s.atoms[i])||s.atoms[i]<0)throw std::invalid_argument("invalid gas composition");
            w+=s.atoms[i]*potentials[i];
        }
        if(!std::isfinite(w))throw std::runtime_error("gas potential outside range");
        base.push_back(w);
        if(s.charge) {
            const double z=static_cast<double>(s.charge);
            ions.push_back({w,z,std::log(std::abs(z))});
            pos|=s.charge>0;neg|=s.charge<0;
        }
    }
    if(!pos||!neg)throw std::invalid_argument("gas needs both charge signs");
    const auto charge_logs=[&](double phi) {
        double p=-std::numeric_limits<double>::infinity(),n=p;
        for(const auto& ion:ions) {
            check(budget);
            const double w=ion.base+ion.charge*phi+ion.log_charge;
            if(!std::isfinite(w))throw std::runtime_error("charge potential outside range");
            if(ion.charge>0)p=logadd(p,w);else n=logadd(n,w);
        }
        return std::pair<double,double>{p,n};
    };
    auto difference=[&](double phi) {auto q=charge_logs(phi);return q.first-q.second;};
    double lo=-1,hi=1;
    for(unsigned i=0;difference(lo)>0;++i){check(budget);if(i==1024||!std::isfinite(lo*2))throw std::runtime_error("charge root not bracketed");lo*=2;}
    for(unsigned i=0;difference(hi)<0;++i){check(budget);if(i==1024||!std::isfinite(hi*2))throw std::runtime_error("charge root not bracketed");hi*=2;}
    // For singly charged ions the two log sums shift by +phi and
    // -phi. Use the analytic crossing only to bound the sign. Keep
    // the same binary midpoints and tie rule near the rounded root.
    double negative=lo,positive=hi;
    if(std::all_of(ions.begin(),ions.end(),[](const Ion& ion){return std::abs(ion.charge)==1;})) {
        const auto [p,n]=charge_logs(0);
        const double center=(n-p)/2;
        const double margin=16*std::numeric_limits<double>::epsilon()*
                            std::max({1.,std::abs(p),std::abs(n)});
        const double left=center-margin,right=center+margin;
        if(left>lo && right<hi && difference(left)<0 && difference(right)>0) {
            negative=left;
            positive=right;
        }
    }
    for(unsigned i=0;i<256;++i) {
        check(budget);const double mid=lo+(hi-lo)/2;
        if(mid==lo||mid==hi)break;
        if(mid>=positive || (mid>negative && difference(mid)>0))hi=mid;
        else lo=mid;
    }
    const double phi=lo+(hi-lo)/2;const auto q=charge_logs(phi);
    if(std::abs(q.first-q.second)>1e-10)throw std::runtime_error("charge root unresolved");
    double logz=-std::numeric_limits<double>::infinity();std::vector<double> weights;
    for(size_t j=0;j<members.size();++j){check(budget);const double w=base[j]+members[j].charge*phi;if(!std::isfinite(w))throw std::runtime_error("gas potential outside range");weights.push_back(w);logz=logadd(logz,w);}
    return {phi,logz,q,std::move(weights)};
}
}
double neutral_gas_log_z(const std::vector<IonGasMember>& members,
                         const std::vector<double>& potentials,const CalculationBudget* budget,
                         std::vector<double>& log_weights) {
    auto gas=gas_partition(members,potentials,budget);
    log_weights=std::move(gas.weights);
    return gas.log_z;
}
IonGasEvaluation evaluate_neutral_gas(const std::vector<IonGasMember>& members,
                                      const std::vector<double>& potentials,
                                      const CalculationBudget* budget,bool allow_negligible_traces) {
    const auto [phi,logz,q,weights]=gas_partition(members,potentials,budget);
    const size_t m=potentials.size();
    IonGasEvaluation out{phi,logz,{},std::vector<double>(m,0),std::vector<std::vector<double>>(m,std::vector<double>(m,0))};
    std::vector<double> positive_atoms(m,0),negative_atoms(m,0);double positive_z=0,negative_z=0;
    for(size_t j=0;j<members.size();++j) {
        check(budget);const auto& s=members[j];const double lf=weights[j]-logz;out.log_fractions.push_back(lf);
        const double x=std::exp(lf);
        for(size_t i=0;i<m;++i)out.mean_atoms[i]+=x*s.atoms[i];
        if(s.charge) {
            const double z=static_cast<double>(s.charge);
            const double w=std::exp(weights[j]+std::log(std::abs(z))-(z>0?q.first:q.second));
            auto& target=z>0?positive_atoms:negative_atoms;
            for(size_t i=0;i<m;++i)target[i]+=w*s.atoms[i];
            if(z>0)positive_z+=w*z;else negative_z+=w*z;
        }
    }
    const double q_over_z=std::exp((q.first+q.second)/2-logz),den=positive_z-negative_z;
    if(!std::isfinite(q_over_z)||!std::isfinite(den)||den<=0)throw std::runtime_error("charge covariance unrepresentable");
    // The charge crossing was checked in logarithms. A vanished
    // covariance term can be ignored only on the opt-in path, where
    // the final state also has to pass the logarithmic balance checks.
    if(q_over_z==0 && !allow_negligible_traces)throw ethermo::MXPartitionUnderflow("charge covariance unrepresentable");
    for(size_t j=0;j<members.size();++j) {
        check(budget);const double x=std::exp(out.log_fractions[j]);
        for(size_t i=0;i<m;++i)for(size_t k=0;k<m;++k)
            out.covariance[i][k]+=x*(members[j].atoms[i]-out.mean_atoms[i])*(members[j].atoms[k]-out.mean_atoms[k]);
    }
    for(size_t i=0;i<m;++i)for(size_t k=0;k<m;++k) {
        out.covariance[i][k]-=q_over_z*(positive_atoms[i]-negative_atoms[i])*(positive_atoms[k]-negative_atoms[k])/den;
        if(!std::isfinite(out.covariance[i][k]))throw std::runtime_error("invalid gas covariance");
    }
    return out;
}
}

namespace {
using V=std::vector<double>; using M=std::vector<V>;
struct Species { V a; double g; int z{}; };
struct Phase { std::vector<Species> members; double target=0; bool ion_gas=false; };
struct Eval { double logz; V x, mean; M cov; double phi{}; V logx; };
struct GasConstraints {
 const ethermo::IdealTPRequest& free;
 const std::vector<std::pair<std::string,double>>& fixed;
};
class Kernel {
 const ethermo::CalculationBudget* budget_;
 const GasConstraints* constraints_;
 bool traces_;
 void checkpoint() const { if(budget_) budget_->checkpoint(); }
 public:
 Kernel(const ethermo::CalculationBudget* b,const GasConstraints* constraints,bool traces)
     : budget_(b),constraints_(constraints),traces_(traces) {}
Eval eval(const Phase& p,const V& lambda) {
 checkpoint();
 if(p.ion_gas) {
  std::vector<ethermo::IonGasMember> members; for(const auto& s:p.members){checkpoint();members.push_back({s.a,s.z,s.g});}
  auto q=ethermo::evaluate_neutral_gas(members,lambda,budget_,traces_);
  Eval out{q.log_z,{},q.mean_atoms,q.covariance,q.potential};
  // A finite log fraction may underflow at a trial potential. The
  // Newton step uses the log partition, mean and covariance above.
  // Check all fractions again at the accepted active gas state.
  for(double logx:q.log_fractions){
   checkpoint();
   double x=std::exp(logx);
   if(!std::isfinite(logx)||!std::isfinite(x))throw std::runtime_error("ion fraction unrepresentable");
   out.x.push_back(x);
  }
  if(traces_)out.logx=std::move(q.log_fractions);
  return out;
 }
 const auto m=lambda.size(); V w; double max=-INFINITY;
 for(const auto& s:p.members){ checkpoint(); double v=-s.g;for(size_t i=0;i<m;++i)v+=s.a[i]*lambda[i];w.push_back(v);max=std::max(max,v); }
 double sum=0;for(double v:w)sum+=std::exp(v-max);if(!(sum>0) || !std::isfinite(sum))throw std::runtime_error("invalid normalization");
 Eval r{max+std::log(sum),{},V(m,0),M(m,V(m,0))};
 for(size_t j=0;j<w.size();++j){checkpoint();double x=std::exp(w[j]-max)/sum;if(!std::isfinite(x))throw std::runtime_error("unrepresentable fraction");if(x<std::numeric_limits<double>::min())throw ethermo::MXPartitionUnderflow("unrepresentable fraction");r.x.push_back(x);for(size_t i=0;i<m;++i)r.mean[i]+=x*p.members[j].a[i];}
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
struct KernelResult{V amounts; double kkt; unsigned iterations; ethermo::detail::MXGasTraces traces;};
KernelResult solve(const std::vector<Phase>& p,const V& inventory){
 V b=inventory;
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
 try{return solve_active(p,b,scale,V(m,0),std::move(phase_n),std::move(active),0);}
 catch(const ethermo::TPSingularError&){
  V lambda;
  const bool paired=ethermo::detail::start_paired_solutions(*this,p,inventory,scale,lambda,phase_n,active);
  if(!paired && !ethermo::detail::start_condensed_binary(*this,p,b,lambda,phase_n,active))throw;
  return solve_active(p,b,scale,std::move(lambda),std::move(phase_n),std::move(active),0,paired);
 }
}
// A row of the gas balances also gives a direction in element-potential
// space. A zero coefficient leaves that species' log activity unchanged.
static bool affects_solid(const ethermo::detail::PairedPhase& row,const std::vector<Phase>& phases,
                          const std::vector<size_t>& active) {
 size_t offset=phases.front().members.size();
 for(size_t k=1;k<phases.size();++k) {
  const size_t end=offset+phases[k].members.size();
  if(std::find(active.begin(),active.end(),k)!=active.end())
   for(size_t i=offset;i<end;++i)if(row.difference[i]!=0)return true;
  offset=end;
 }
 return false;
}
// In a cold halide mixture, introducing a forced cation can put almost
// all negative charge on the halogen. Its balance then has the same
// gradient as the cation balance. Start the anion and electron at equal
// partial pressures, preserving the leading cation and all active solids.
bool restore_electron_seed(const std::vector<Phase>& phases,const std::vector<size_t>& active,
                            const Eval& trial,const ethermo::detail::MXBalanceProjection& projection,
                            const ethermo::detail::PhaseBalances& basis,V& x) {
 const auto& gas=phases.front().members;
 const size_t n=gas.size(),m=projection.elements.size();
 size_t electron=n,positive=n,negative=n;
 for(size_t i=0;i<n;++i) {
  if(projection.ordered[i]->name=="e-")electron=i;
  if(gas[i].z>0 && (positive==n || trial.x[i]>trial.x[positive]))positive=i;
  if(gas[i].z==-1 && (negative==n || trial.x[i]>trial.x[negative]))negative=i;
 }
 if(electron==n || positive==n || negative==n || electron==negative)return false;
 double excess=gas[electron].g-gas[negative].g;
 for(size_t j=0;j<m;++j)excess+=gas[negative].a[j]*x[j];
 if(!(excess>0) || !std::isfinite(excess))return false;
 for(const auto& row:basis.vapor) {
  checkpoint();
  if(row.difference[positive] || !row.difference[negative] || affects_solid(row,phases,active))continue;
  for(size_t j=0;j<m;++j)x[j]-=excess*row.direction[j]/row.difference[negative];
  return true;
 }
 return false;
}
// Two active silicates can span both incoming solution components even
// when an independent gas carrier leaves spare elemental coordinates.
// Pivot instead of adding a dependent phase equation to Newton.
bool dependent_solution(const std::vector<Phase>& p,const std::vector<size_t>& active,
                        size_t entering,const ethermo::detail::PhaseBalances& basis) {
 if(active.size()<3 || active.front()!=0 || p[entering].members.size()!=2)return false;
 size_t offset=0,solid_rows=0;
 for(size_t k=0;k<entering;++k)offset+=p[k].members.size();
 for(const auto& row:basis.vapor) {
  checkpoint();
  if(affects_solid(row,p,active))++solid_rows;
  else if(row.difference[offset] || row.difference[offset+1])return false;
 }
 return solid_rows==active.size()-1;
}
KernelResult solve_active(const std::vector<Phase>& p,const V& b,double scale,V lambda,
                          V phase_n,std::vector<size_t> active,unsigned iterations,bool preserve_initial_amounts=false,
                          const ethermo::detail::MXBalanceProjection* projection=nullptr){
 const size_t m=b.size();
 // A pure solid can leave less than a machine epsilon of the feed
 // for the solution. Let the projected equations determine how much
 // enters, without assigning a macroscopic initial amount.
 const bool trace_entry=projection &&
     std::count_if(p.begin()+1,p.end(),[](const auto& phase){return phase.members.size()>1;})==1;
 bool restarted=false;
 std::vector<std::vector<size_t>> history;
 for(int outer=0;outer<500;++outer){checkpoint();
  std::sort(active.begin(),active.end());
  if(std::find(history.begin(),history.end(),active)!=history.end()){
   if(restarted || !ethermo::detail::start_condensed_binary(*this,p,b,lambda,phase_n,active))
    throw ethermo::MXActiveSetStall("active-set cycle or unresolved progress");
   restarted=true;
   history.clear();
  }
  history.push_back(active);
  V x(m+active.size(),0);
  for(size_t i=0;i<m;++i)x[i]=lambda[i];
  for(size_t k=0;k<active.size();++k){
   const auto n=phase_n[active[k]];
   x[m+k]=(trace_entry || (preserve_initial_amounts && outer==0)) ? n : std::max(n,1e-6);
  }
  std::optional<ethermo::detail::PhaseBalances> basis;
  const auto evaluate=[&](const V& point){
   auto state=trial(p,b,active,point);
   if(projection)projection->apply(state,active,point,scale,basis);
   return state;
  };
  bool success=false, remove=false;size_t remove_k=0;
  // The accepted line search step already holds the phase data and
  // Jacobian for x. Rebuild them whenever the active set changes.
  auto y=evaluate(x);
  for(int iter=0;iter<200;++iter){checkpoint();++iterations;double old=norm(y.residual);if(old<1e-12){success=true;break;}
   V rhs=y.residual;for(double& v:rhs)v=-v;V dx;
   try {dx=linear(y.jac,rhs);}
   catch(const ethermo::TPSingularError&) {
    if(!projection || !basis || iter!=0 || outer!=0 ||
       !restore_electron_seed(p,active,y.phases.front(),*projection,*basis,x))throw;
    y=evaluate(x);
    continue;
   }
   double cap=norm(dx), step=cap>5?5/cap:1;
   double boundary=INFINITY;size_t at=0;for(size_t k=0;k<active.size();++k)if(dx[m+k]<0 && -x[m+k]/dx[m+k]<boundary){boundary=-x[m+k]/dx[m+k];at=k;}
   if(boundary<1e-8){remove=true;remove_k=at;break;}
   if(boundary<INFINITY)step=std::min(step,.995*boundary);bool accept=false;
   for(int ls=0;ls<40;++ls) {
    checkpoint();
    V xx=x;
    for(size_t i=0;i<x.size();++i)xx[i]+=step*dx[i];
    try {
     auto next=evaluate(xx);
     if(norm(next.residual)<old*(1-1e-4*step)) {
      x=std::move(xx);
      y=std::move(next);
      accept=true;
      break;
     }
    } catch(const std::runtime_error&) {}
    step*=.5;
   }
   if(!accept)throw ethermo::MXActiveSetStall("active Newton line search failed");
  }
  for(size_t i=0;i<m;++i)lambda[i]=x[i];for(size_t k=0;k<active.size();++k)phase_n[active[k]]=x[m+k];
  if(remove){phase_n[active[remove_k]]=0;active.erase(active.begin()+remove_k);if(active.empty())throw ethermo::MXActiveSetStall("empty active set");continue;}
  if(!success)throw ethermo::MXActiveSetStall("active Newton iteration limit");
  checkpoint();(void)linear(y.jac,V(x.size(),1));size_t worst=p.size();double violation=1e-9;bool ambiguous=false;
  for(size_t k=0;k<p.size();++k)if(std::find(active.begin(),active.end(),k)==active.end()){checkpoint();double f=y.phases[k].logz-p[k].target;if(f>violation){violation=f;worst=k;}else if(f>=-1e-8 && f<=1e-9)ambiguous=true;}
  if(worst!=p.size()){
   // Try every single replacement; retain independent phase gradients and
   // prefer one whose present mean compositions admit nonnegative balances.
   // The means of solutions may change later, so this is a pivot heuristic,
   // not a feasibility proof. Full KKT validation remains mandatory.
   if(active.size()>=m || (trace_entry && basis && dependent_solution(p,active,worst,*basis))){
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
    if(chosen==active.size())throw ethermo::MXActiveSetStall("no independent phase pivot");
    phase_n[active[chosen]]=0;active=best_candidate;
    for(size_t k=0;k<active.size();++k)phase_n[active[k]]=std::max(best_n[k],1e-6);
    continue;
   }
   phase_n[worst]=trace_entry && p[worst].members.size()>1 ? 0. : 1e-5;
   active.push_back(worst);
   continue;
  }
  if(ambiguous)throw ethermo::MXPhaseIndeterminate();
  return finish(p,b,active,x,y,scale,iterations);
 }
 throw ethermo::MXActiveSetStall("active-set iteration limit");
}
KernelResult projected(const std::vector<Phase>& phases,const V& b,double scale,
                       ethermo::detail::ProjectedSolutionSeed& seed){
 return solve_active(phases,b,scale,std::move(seed.potentials),std::move(seed.phase_amounts),
                     std::move(seed.active),seed.iterations);
}
KernelResult from_forced_cations(const std::vector<Phase>& phases,V b,V lambda,
                                 const std::vector<size_t>& neutral_atoms,bool condensed=false){
 // Removing a fixed gas can leave just its cation to carry the remaining
 // element. Seed its full balance and the corresponding electrons together.
 // All other atoms start neutral. Only the initial potentials use this split.
 const auto& gas=phases.front();
 const double scale=*std::max_element(b.begin(),b.end());
 // A fixed atom and its ion can both be absent from the free gas.
 // Seed single-element condensates using their pure or solution
 // activities. Keep every competing vapor in the Newton solve.
 std::vector<bool> bound(b.size(),false);
 V amounts(phases.size(),0);
 std::vector<size_t> active{0};
 if(condensed)for(size_t k=1;k<phases.size();++k) {
  checkpoint();
  const auto& group=phases[k].members;
  std::vector<size_t> elements;
  for(const auto& row:group){
   const auto it=std::find(row.a.begin(),row.a.end(),1.);
   if(it==row.a.end() || std::count_if(row.a.begin(),row.a.end(),[](double n){return n>0;})!=1)
    throw ethermo::TPSingularError("singular");
   const auto e=static_cast<size_t>(it-row.a.begin());
   if(bound[e])throw ethermo::TPSingularError("singular");
   bound[e]=true;
   elements.push_back(e);
   amounts[k]+=b[e]/scale;
  }
  for(size_t j=0;j<elements.size();++j){
   const auto e=elements[j];
   lambda[e]=group[j].g+std::log((b[e]/scale)/amounts[k]);
  }
  active.push_back(k);
 }
 std::vector<int> charge(b.size(),0);
 double electrons=0,total=0;
 for(size_t e=0;e<b.size();++e){
  checkpoint();
  b[e]/=scale;
  if(!(b[e]>1e-12))throw ethermo::TPSingularError("singular");
  if(bound[e])continue;
  total+=b[e];
  if(neutral_atoms[e]!=gas.members.size())continue;
  for(const auto& phase:phases)for(const auto& s:phase.members){
   checkpoint();
   if(s.a[e]==0)continue;
   if(charge[e] || !phase.ion_gas || s.z<=0 || s.a[e]!=1 ||
      std::count_if(s.a.begin(),s.a.end(),[](double n){return n>0;})!=1)
    throw ethermo::TPSingularError("singular");
   charge[e]=s.z;
   lambda[e]=s.g+gas.target;
  }
  if(!charge[e])throw ethermo::TPSingularError("singular");
  electrons+=charge[e]*b[e];
 }
 total+=electrons;
 const auto electron=std::find_if(gas.members.begin(),gas.members.end(),[](const auto& s){
  return s.z==-1 && std::none_of(s.a.begin(),s.a.end(),[](double n){return n>0;});
 });
 // A pure condensate can carry the entire missing neutral atom.
 // Its gas seed needs no forced electrons. The full gas partition
 // still computes charge neutrality at every Newton step.
 const bool neutral_start=condensed && !constraints_;
 if(electron==gas.members.end() || !(total>0) || !std::isfinite(total) ||
    (!neutral_start && !(electrons>0)))
  throw ethermo::TPSingularError("singular");
 const double phi=electrons>0 ? -electron->g-gas.target-std::log(electrons/total) : 0.;
 for(size_t e=0;e<b.size();++e){
  if(bound[e])continue;
  lambda[e]+=std::log(b[e]/total)-charge[e]*phi;
  if(!std::isfinite(lambda[e]))throw ethermo::TPSingularError("singular");
 }
 amounts[0]=total;
 if(condensed && phases.size()==2 && phases[1].members.size()==2)
  return ethermo::detail::solve_atomic_binary(*this,phases,b,scale,std::move(lambda),amounts,active); return solve_active(phases,b,scale,std::move(lambda),std::move(amounts),std::move(active),0);
}
KernelResult from_atoms(const std::vector<Phase>& phases,V b,
                        const ethermo::IdealTPRequest& request,const std::vector<ethermo::Species>& data){
 // At zero potentials a strongly bound molecule can dominate the gas
 // Jacobian. Recover each element potential from a neutral monatomic gas
 // in the same MX system, then restore all charged species for Newton.
 auto neutral=request;
 neutral.gas_species.clear();
 const auto& gas=phases.front();
 std::vector<size_t> atoms(b.size(),gas.members.size());
 V lambda(b.size());
 for(size_t j=0;j<gas.members.size();++j){
  checkpoint();
  const auto& s=gas.members[j];
  if(s.z)continue;
  const auto atom=std::find(s.a.begin(),s.a.end(),1.);
  if(atom!=s.a.end() && std::count_if(s.a.begin(),s.a.end(),[](double n){return n>0;})==1){
   const auto e=static_cast<size_t>(atom-s.a.begin());
   atoms[e]=neutral.gas_species.size();
   lambda[e]=s.g+gas.target;
  }
  neutral.gas_species.push_back(request.gas_species[j]);
 }
 if(!constraints_ && phases.size()==2 && phases[1].members.size()==1){
  // The only neutral carrier of an element can be a pure condensate.
  // Gas-only initialization through its trace ions loses the balance
  // derivative. Start with that phase active and retain all ions.
  const auto& solid=phases[1].members.front().a;
  const auto it=std::find(solid.begin(),solid.end(),1.);
  if(it==solid.end())throw ethermo::TPSingularError("singular");
  const auto e=static_cast<size_t>(it-solid.begin());
  for(const auto& row:gas.members){
   checkpoint();
   if(!row.z && row.a[e]>0)throw ethermo::TPSingularError("singular");
  }
  return from_forced_cations(phases,std::move(b),std::move(lambda),atoms,true);
 }
 if(constraints_ && phases.size()>1){
  try{return from_forced_cations(phases,b,lambda,atoms,true);}
  catch(const ethermo::PhaseRefinementError&){checkpoint();} // Try the gas-only seed as well.
 }
 if(std::find(atoms.begin(),atoms.end(),gas.members.size())!=atoms.end()){
  if(!constraints_)return from_forced_cations(phases,std::move(b),std::move(lambda),atoms);
  try{return from_forced_cations(phases,b,std::move(lambda),atoms);}
  catch(const ethermo::TPSingularError&){
   checkpoint();
   return solve(phases,std::move(b));
  }
 }
 const auto seed=ethermo::solve_ideal_tp(neutral,data);
 V amounts(phases.size(),0);
 for(size_t j=0;j<seed.result.amounts.size();++j){
  checkpoint();
  amounts[seed.phase_indices[j]]+=seed.result.amounts[j].moles;
 }
 if(!(amounts[0]>0))throw ethermo::TPSingularError("singular");
 const double scale=*std::max_element(b.begin(),b.end());
 for(size_t e=0;e<b.size();++e){
  const double fraction=seed.result.amounts[atoms[e]].moles/amounts[0];
  if(!(fraction>0))throw ethermo::TPSingularError("singular");
  lambda[e]+=std::log(fraction);
  b[e]/=scale;
  if(!std::isfinite(lambda[e]) || !(b[e]>1e-12))throw ethermo::TPSingularError("singular");
 }
 std::vector<size_t> active;
 for(size_t k=0;k<amounts.size();++k)if(amounts[k]>0){
  amounts[k]/=scale;
  if(!std::isfinite(amounts[k]) || !(amounts[k]>0))throw ethermo::TPSingularError("singular");
  active.push_back(k);
 }
 return solve_active(phases,b,scale,std::move(lambda),std::move(amounts),std::move(active),seed.result.iterations);
}
// Certify the solved constraints before using their exact input values.
// Recompute fractions from the returned amounts so that stationarity,
// balances and the dual gap below all refer to the reported state.
V exact_gas(const Eval& gas,double& total){
 const auto first=constraints_->free.gas_species.size();
 if(!(total>0) || gas.x.size()!=first+constraints_->fixed.size())
  throw ethermo::TPNumericalError("MX FIX requires a positive gas phase");
 V amounts;
 amounts.reserve(gas.x.size());
 double sum=0,free_moles=0;
 for(size_t j=0;j<gas.x.size();++j){
  checkpoint();
  double n=total*gas.x[j];
  if(j>=first){
   const double target=constraints_->fixed[j-first].second;
   if(!std::isfinite(n) || std::abs(n/target-1)>1e-12+8*std::numeric_limits<double>::epsilon())
    throw ethermo::TPNumericalError("MX fixed gas amount failed verification");
   n=target;
  }else free_moles+=n;
  sum+=n;
  amounts.push_back(n);
 }
 if(!std::isfinite(sum) || !(sum>free_moles) || std::abs(sum/total-1)>1e-9)
  throw ethermo::TPNumericalError("MX fixed gas total failed verification");
 total=sum;
 return amounts;
}
KernelResult finish(const std::vector<Phase>& p,const V& b,const std::vector<size_t>& active,
                    const V& x,const Trial& y,double scale,unsigned iterations){
  const size_t m=b.size();
  const V lambda(x.begin(),x.begin()+m);
  ethermo::detail::MXGasTraces traces;
  V amounts,recomputed(m,0);double primal=0,dual=0,kkt=norm(y.residual);for(size_t j=0;j<m;++j)dual+=b[j]*lambda[j];
  for(size_t k=0;k<p.size();++k){checkpoint();auto it=std::find(active.begin(),active.end(),k);if(it==active.end())kkt=std::max(kkt,std::max(0.0,y.phases[k].logz-p[k].target));double normalized=it==active.end()?0:x[m+(it-active.begin())];double n=normalized*scale;if(!std::isfinite(n))throw std::runtime_error("phase overflow");
   const double original_n=n;
   V corrected;
   if(constraints_ && k==0){
    corrected=exact_gas(y.phases[k],n);
    normalized=n/scale;
   }
   for(size_t j=0;j<p[k].members.size();++j){
    double frac=y.phases[k].x[j],amount=n*frac;
    if(!corrected.empty()){amount=corrected[j];frac=amount/n;}
    if(traces_ && p[k].ion_gas && n>0 &&
       (!constraints_ || j<constraints_->free.gas_species.size()) &&
       (frac<std::numeric_limits<double>::min() || amount<std::numeric_limits<double>::min())) {
     // Reapplying FIX can change the total by a rounding unit. Keep
     // the original free amount and recheck its new gas fraction.
     const double log_n=std::log(original_n)+y.phases[k].logx.at(j);
     const auto& sp=p[k].members[j];
     double station=sp.g+(log_n-std::log(n))+p[k].target-sp.z*y.phases[k].phi;
     for(size_t i=0;i<m;++i)station-=sp.a[i]*lambda[i];
     traces.record(amounts.size(),log_n,station,kkt);
     amounts.push_back(0);
     continue;
    }
    if(n>0 && p[k].ion_gas && frac<std::numeric_limits<double>::min())
     throw std::runtime_error("ion fraction unrepresentable");
    if(n>0 && (!std::isfinite(amount)||amount<std::numeric_limits<double>::min()))
     throw std::runtime_error("species amount unrepresentable");
    amounts.push_back(amount);
    if(normalized>0){const auto& sp=p[k].members[j];double station=sp.g+std::log(frac)+p[k].target-sp.z*y.phases[k].phi;for(size_t i=0;i<m;++i){recomputed[i]+=(amount/scale)*sp.a[i];station-=sp.a[i]*lambda[i];}if(!std::isfinite(station)||std::abs(station)>1e-9)throw std::runtime_error("component KKT failed");kkt=std::max(kkt,std::abs(station));primal+=normalized*frac*(sp.g+std::log(frac)+p[k].target);}}
  }
  for(size_t i=0;i<m;++i)if(!std::isfinite(recomputed[i])||std::abs(recomputed[i]-b[i])>1e-9*b[i])throw std::runtime_error("returned balance failed");
  if(!std::isfinite(primal)||!std::isfinite(dual)||std::abs(primal-dual)>1e-9*(1+std::abs(primal)+std::abs(dual)))throw std::runtime_error("dual gap failed");
  return {std::move(amounts),kkt,iterations,std::move(traces)};
}

};

enum class IonStart { initial, saturation, atoms };
} // namespace
namespace ethermo {
static IdealTPResult solve_ion_ideal_tp_once(const IdealTPRequest& request,const std::vector<Species>& data,
                                            const detail::BinaryVolumeStart* seed,IonStart start=IonStart::initial,double volume=0,
                                            const Result* pure=nullptr,const GasConstraints* constraints=nullptr) {
 const auto checkpoint=[&](){if(request.budget)request.budget->checkpoint();}; checkpoint();
 if(!std::isfinite(request.temperature_K)||request.temperature_K<=0 || !std::isfinite(request.pressure_Pa)||request.pressure_Pa<=0) throw std::invalid_argument("Invalid ideal TP temperature or pressure");
 std::vector<int> active_elements; V inventory;
 const auto& remaining=constraints ? constraints->free.element_moles : request.element_moles;
 for(size_t e=0;e<element_count;++e){double b=remaining[e];if(!std::isfinite(b)||b<0)throw std::invalid_argument("Invalid element balance");if(b>0){active_elements.push_back(static_cast<int>(e));inventory.push_back(b);}}
 // Each prescribed gas gets one independent amount equation. Its real
 // atoms were already subtracted from the feed. Its actual charge and
 // thermodynamic data stay in the gas partition, including the electron.
 if(constraints)for(const auto& item:constraints->fixed)inventory.push_back(item.second);
 if(inventory.empty() || request.condensed_groups.size()>(request.gas_species.empty()?200u:199u))throw std::invalid_argument("Invalid ideal TP phase count or inventory");
 std::vector<Phase> phases;std::vector<const Species*> ordered;std::vector<size_t> group_indices;std::set<std::string> seen;
 auto add_group=[&](const std::vector<std::string>& names,size_t index,bool gas){
  checkpoint();if(names.empty()||names.size()>(gas?512u:100u))throw std::invalid_argument("Invalid ideal phase size");Phase phase;phase.ion_gas=gas;phase.target=gas?std::log(request.pressure_Pa)-std::log(standard_pressure):0;
  for(const auto& name:names){checkpoint();if(!seen.insert(name).second)throw std::invalid_argument("Duplicate ideal phase species: "+name);
   const auto& s=find_species(data,name);
   const bool fixed=constraints && gas && ordered.size()>=constraints->free.gas_species.size();
   V a;bool has=false;for(size_t e=0;e<element_count;++e){double v=s.atoms[e];if(!std::isfinite(v)||v<0 || (v>0 && !fixed && remaining[e]==0))throw std::invalid_argument("Invalid or incompatible species composition: "+name);has|=v>0;}
   if(name=="e-" && (has || s.charge!=-1 || s.condensed))throw std::invalid_argument("Invalid electron record");
   if((s.charge && !gas) || s.condensed==gas)throw std::invalid_argument("Invalid ideal phase species: "+name);
   if(!has && !(gas && name=="e-" && s.charge==-1))throw std::invalid_argument("Species has no element composition: "+name);
   if(!fixed)for(size_t e:active_elements)a.push_back(s.atoms[e]);
   if(constraints)a.resize(inventory.size(),0);
   if(fixed)a[active_elements.size()+ordered.size()-constraints->free.gas_species.size()]=1;
   phase.members.push_back({std::move(a),nasa_properties(s,request.temperature_K).g_rt,s.charge});ordered.push_back(&s);group_indices.push_back(index);
  }phases.push_back(std::move(phase));
 };
 if(!request.gas_species.empty())add_group(request.gas_species,0,true);
 for(size_t i=0;i<request.condensed_groups.size();++i)add_group(request.condensed_groups[i],i+1,false);
 if(phases.empty()||request.gas_species.empty())throw std::invalid_argument("Ionized model needs gas candidates");
 bool pos=false,neg=false,electron=false;for(const auto* s:ordered){pos|=s->charge>0;neg|=s->charge<0;electron|=s->name=="e-" && s->charge==-1 && !s->condensed;}
 if(!pos||!neg||!electron)throw std::invalid_argument("Ionized model requires electron and both signs of charge");
 Kernel kernel(request.budget,constraints,request.allow_negligible_traces);
 Request req{request.temperature_K,request.pressure_Pa,request.element_moles,{},true};
 req.budget=request.budget;
 if(volume){req.pressure_Pa=0;req.volume_m3=volume;}
 std::vector<int> core;
 std::optional<Kernel::KernelResult> closed;
 if(!pure && !seed && (start==IonStart::initial || volume || constraints)) {
  Request residue=req;
  residue.element_moles=remaining;
  const auto* pinned=constraints ? constraints->free.pinned_feed : request.pinned_feed;
  closed=detail::closed_solution_pair(kernel,phases,residue,active_elements,ordered,
                                      request.gas_species.size(),inventory,pinned);
 }
 if(volume && constraints && !closed)throw TPSingularError("No verified fixed-ion saturation at prescribed volume");
 const bool molecular=!constraints && detail::needs_molecular_seed(request,data,ordered);
 auto solved=closed ? std::move(*closed) : pure ? detail::retry_from_pure(kernel,phases,inventory,ordered,group_indices,*pure,req,active_elements,core,
                             constraints ? constraints->free.pinned_feed : request.pinned_feed,&remaining,molecular) :
    seed ? detail::retry_binary_volume(kernel,phases,inventory,*seed) :
    start==IonStart::atoms ? kernel.from_atoms(phases,inventory,request,data) :
    start==IonStart::saturation ?
    detail::saturated_binary(kernel,phases,inventory,req,active_elements,ordered,core,true) :
    kernel.solve(phases,inventory);
 IdealTPResult out;out.phase_indices=std::move(group_indices);
 out.result.ionized=true;out.result.temperature_K=request.temperature_K;
 out.result.pressure_Pa=volume ? std::exp(phases.front().target+std::log(standard_pressure)) : request.pressure_Pa;
 out.result.input_element_moles=request.element_moles;out.result.max_kkt_residual=solved.kkt;out.result.iterations=solved.iterations;
 double gas_n=0;std::vector<double> group_n(request.condensed_groups.size()+1,0);
 for(size_t i=0;i<ordered.size();++i){checkpoint();double n=solved.amounts[i];if(!std::isfinite(n)||n<0)throw TPNumericalError("Invalid ideal species amount");out.result.amounts.push_back({ordered[i]->name,ordered[i]->condensed,n,ordered[i]->charge});group_n[out.phase_indices[i]]+=n;if(!std::isfinite(group_n[out.phase_indices[i]]))throw TPNumericalError("Ideal phase amount overflow");}
 const bool traced=!solved.traces.entries.empty();
 if(traced) {
  solved.traces.mark(out.result);
  detail::verify_mx_trace_properties(out.result,data,request.element_moles,request.allow_negligible_traces);
 }
 gas_n=group_n[0];
 double positive=0,negative=0;
 for(const auto& a:out.result.amounts){checkpoint();const double q=a.moles*a.charge;if(!std::isfinite(q))throw TPNumericalError("Ion charge overflow");if(q>0)positive+=q;else negative-=q;}
 if(!traced && gas_n>0 && (!(positive>0)||!(negative>0)||!std::isfinite(positive)||!std::isfinite(negative)||std::abs(positive-negative)>1e-9*std::max(positive,negative)))throw TPNumericalError("Ion charge balance failed");
 out.result.charge_residual_mol=constraints ? detail::FixedChargeGroup::residual(out.result.amounts) : positive-negative;
 if(!constraints && traced)
  detail::verify_ionized_charge(out.result,positive,negative,{},true,"MX trace charge balance failed");
 if(constraints)detail::verify_ionized_charge(out.result,positive,negative,constraints->fixed,traced,
                                            "MX FIX charge balance failed");
 auto& prop=out.result.properties;
 for(size_t i=0;i<ordered.size();++i){checkpoint();double n=solved.amounts[i];if(n==0)continue;double total=group_n[out.phase_indices[i]];double fraction=n/total;
  if(!std::isfinite(fraction)||fraction<std::numeric_limits<double>::min())throw TPNumericalError("Ideal mixture fraction is unrepresentable");
  const auto q=nasa_properties(*ordered[i],request.temperature_K);double correction=std::log(fraction);
  if(out.phase_indices[i]==0)correction+=phases.front().target;
  prop.enthalpy_J+=n*q.h_J_mol;prop.entropy_J_per_K+=n*(q.s_J_mol_K-gas_constant*correction);prop.frozen_heat_capacity_J_per_K+=n*q.cp_J_mol_K;
 }
 prop.gibbs_energy_J=prop.enthalpy_J-request.temperature_K*prop.entropy_J_per_K;
 if(gas_n==0) prop.ideal_gas_volume_m3=0;
 else {
  // Computing n/P first can underflow even if multiplication by R*T would
  // yield an ordinary representable volume. Check the final scale instead.
  const double log_volume=std::log(gas_n)+std::log(gas_constant)+std::log(request.temperature_K)-std::log(out.result.pressure_Pa);
  if(!std::isfinite(log_volume) || log_volume<std::log(std::numeric_limits<double>::min()) ||
     log_volume>std::log(std::numeric_limits<double>::max()))
   throw TPNumericalError("Ideal gas volume is not representable");
  prop.ideal_gas_volume_m3=std::exp(log_volume);
  if(!std::isfinite(prop.ideal_gas_volume_m3) || prop.ideal_gas_volume_m3<std::numeric_limits<double>::min())
   throw TPNumericalError("Ideal gas volume is not representable");
 }
 for(size_t e=0;e<element_count;++e){double sum=0;for(size_t i=0;i<ordered.size();++i){checkpoint();sum+=solved.amounts[i]*ordered[i]->atoms[e];}out.result.element_residuals_mol[e]=sum-request.element_moles[e];double tolerance=request.element_moles[e]>0?1e-9*request.element_moles[e]:0;if(!std::isfinite(sum)||std::abs(out.result.element_residuals_mol[e])>tolerance)throw TPNumericalError("Ideal TP balance verification failed");}
 if(!std::isfinite(prop.enthalpy_J)||!std::isfinite(prop.entropy_J_per_K)||!std::isfinite(prop.gibbs_energy_J)||!std::isfinite(prop.frozen_heat_capacity_J_per_K)||!std::isfinite(prop.ideal_gas_volume_m3))throw TPNumericalError("Ideal TP properties not representable");
 // The trace test uses physical stoichiometry, never the independent
 // amount equations. Also check the residual feed without pinned gases.
 try {
  if(constraints){
   Request residue=req;
   residue.element_moles=remaining;
   residue.ionized=false; // The remaining gas need not be electrically neutral.
   auto rows=ordered;
   auto state=out.result;
   const auto first=constraints->free.gas_species.size(),last=request.gas_species.size();
   rows.erase(rows.begin()+first,rows.begin()+last);
   state.amounts.erase(state.amounts.begin()+first,state.amounts.begin()+last);
   state.input_element_moles=remaining;
   double free_gas=0;
   for(size_t j=0;j<first;++j)free_gas+=state.amounts[j].moles;
   // Check the remaining material on its own so that a large FIX
   // cannot conceal an imbalance between two trace species.
   detail::check_binary_traces(residue,constraints->free,active_elements,core,rows,state,free_gas,true);
   if(traced)detail::MXBalanceProjection{residue,active_elements,rows,constraints->free.pinned_feed}.verify_traces(state.amounts);
   active_elements.clear();
   for(size_t e=0;e<element_count;++e)if(request.element_moles[e]>0)active_elements.push_back(static_cast<int>(e));
  }
  detail::check_binary_traces(req,request,active_elements,core,ordered,out.result,gas_n,constraints || molecular);
  if(traced)detail::MXBalanceProjection{req,active_elements,ordered,request.pinned_feed}.verify_traces(out.result.amounts);
 } catch(const TPNumericalError&){
  const bool retry_fixed=constraints && !pure && !volume &&
    std::any_of(request.condensed_groups.begin(),request.condensed_groups.end(),
        [](const auto& group){return group.size()>1;});
  if(start!=IonStart::initial && !retry_fixed)throw;
  throw TPSingularError(mx_trace_balance_failure);
 }
 checkpoint();return out;
}
IdealTPResult detail::retry_ion_ideal_tv(const IdealTPRequest& request,const std::vector<Species>& data,
                                      double volume,const Result& seed) {
 return solve_ion_ideal_tp_once(request,data,nullptr,IonStart::initial,volume,&seed);
}
IdealTPResult detail::saturated_ion_solution_tv(const IdealTPRequest& request,const std::vector<Species>& data,double volume) {
 return solve_ion_ideal_tp_once(request,data,nullptr,IonStart::saturation,volume);
}
IdealTPResult detail::retry_ion_ideal_tp(const IdealTPRequest& request,const std::vector<Species>& data,
                                         const BinaryVolumeStart& seed) {
 return solve_ion_ideal_tp_once(request,data,&seed);
}
IdealTPResult detail::retry_ion_ideal_tp(const IdealTPRequest& request,const std::vector<Species>& data,
                                         const Result& pure) {
 return solve_ion_ideal_tp_once(request,data,nullptr,IonStart::initial,0,&pure);
}
// Seed the neutral subsystem without elements whose only carrier
// is a monatomic cation. Restore the ions before the first full
// Newton trial. Their amounts are free variables in that solve.
static Result solution_start(IdealTPRequest free,const std::vector<Species>& data,
                             const std::vector<std::pair<std::string,double>>& fixed,
                             double electrons,bool charged_volume) {
 std::vector<double> forced(free.gas_species.size());
 double ions=0;
 if(charged_volume) {
  std::array<size_t,element_count> count{},index{};
  for(size_t i=0;i<free.gas_species.size();++i) {
   check(free.budget);
   const auto& row=find_species(data,free.gas_species[i]);
   for(size_t e=0;e<element_count;++e)if(row.atoms[e]>0){++count[e];index[e]=i;}
  }
  for(const auto& group:free.condensed_groups)for(const auto& name:group) {
   check(free.budget);
   const auto& row=find_species(data,name);
   for(size_t e=0;e<element_count;++e)if(row.atoms[e]>0)count[e]=2; // Never forced into the gas.
  }
  for(size_t e=0;e<element_count;++e)if(count[e]==1 && free.element_moles[e]>0) {
   const auto& row=find_species(data,free.gas_species[index[e]]);
   if(row.charge!=1 || row.atoms[e]!=1 ||
      std::count_if(row.atoms.begin(),row.atoms.end(),[](double x){return x>0;})!=1)continue;
   ions+=free.element_moles[e];
   forced[index[e]]=free.element_moles[e];
   free.element_moles[e]=0;
  }
  electrons+=ions;
  for(const auto& item:fixed)ions+=item.second;
 }
 const auto state=detail::neutral_mx_seed(free,data,charged_volume ? ions+electrons : 0.);
 Result seed;
 seed.temperature_K=state.temperature_K;
 seed.pressure_Pa=free.pressure_Pa;
 size_t next=0;
 for(size_t i=0;i<free.gas_species.size();++i) {
  check(free.budget);
  const auto& name=free.gas_species[i];
  const auto& row=find_species(data,name);
  if(row.charge)seed.amounts.push_back({name,false,name=="e-"?electrons:forced[i],row.charge});
  else {
   if(next>=state.amounts.size() || state.amounts[next].name!=name)
    throw TPNumericalError("Incomplete neutral gas seed for MX");
   seed.amounts.push_back(state.amounts[next++]);
  }
 }
 for(const auto& [name,n]:fixed)
  seed.amounts.push_back({name,false,n,find_species(data,name).charge});
 seed.amounts.insert(seed.amounts.end(),state.amounts.begin()+next,state.amounts.end());
 return seed;
}
static std::optional<IdealTPResult> try_molecular_ion_start(const IdealTPRequest& request,const std::vector<Species>& data) {
 return detail::molecular_mx_start(request,data,[&](const IdealTPRequest& q) {
  const auto seed=solution_start(q,data,{},0,true);
  return solve_ion_ideal_tp_once(q,data,nullptr,IonStart::atoms,0,&seed);
 },[&](const Result& seed){return detail::retry_ion_ideal_tp(request,data,seed);});
}
IdealTPResult solve_ion_ideal_tp(const IdealTPRequest& request,const std::vector<Species>& data) {
 try{return solve_ion_ideal_tp_once(request,data,nullptr);}
 catch(const MXActiveSetStall&){
  if(auto result=try_molecular_ion_start(request,data))return std::move(*result);
  throw;
 }
 catch(const MXPartitionUnderflow&){
  if(auto result=try_molecular_ion_start(request,data))return std::move(*result);
  throw;
 }
 catch(const TPSingularError& error){
  if(auto result=try_molecular_ion_start(request,data))return std::move(*result);
  const auto& groups=request.condensed_groups;
  if(std::any_of(groups.begin(),groups.end(),[](const auto& group){return group.size()==2;})){
   try{return solve_ion_ideal_tp_once(request,data,nullptr,IonStart::saturation);}
   catch(const std::runtime_error&){ /* Preserve the original failure on an unsuccessful restart. */ }
  }
  if(std::string_view(error.what())!=mx_trace_balance_failure &&
     (groups.size()==1 || std::any_of(groups.begin(),groups.end(),[](const auto& group){return group.size()>1;}))){
   try{return solve_ion_ideal_tp_once(request,data,nullptr,IonStart::atoms);}
   catch(const std::runtime_error&){ /* Report the initial singular system if no restart verifies. */ }
  }
  throw;
 }
}
static IdealTPResult solve_fixed_ions(const IdealTPRequest& free,const std::vector<Species>& data,
                                      const std::vector<std::pair<std::string,double>>& fixed,
                                      const ElementVector& total,double volume,const Result* previous=nullptr) {
 check(free.budget);
 if(fixed.empty() || fixed.size()>512 || free.gas_species.size()>512-fixed.size())
  throw std::invalid_argument("Invalid MX fixed gas count");
 IdealTPRequest full=free;
 full.element_moles=total;
 // The gas partition and its final joint charge check include every
 // prescribed gas. Only the pinned solids are outside this full state.
 detail::FixedPhaseFeed mobile;
 full.pinned_feed=nullptr;
 if(free.pinned_feed) {
  mobile.original=free.pinned_feed->original;
  for(const auto& item:free.pinned_feed->fixed)
   if(item.first->condensed)mobile.fixed.push_back(item);
  if(!mobile.fixed.empty())full.pinned_feed=&mobile;
 }
 ElementVector used{};
 detail::FixedChargeGroup charge;
 double gas=0;
 for(const auto& [name,n]:fixed){
  check(free.budget);
  const auto& row=find_species(data,name);
  if(row.condensed || row.charge<0 || name=="e-" || !std::isfinite(n) || n<std::numeric_limits<double>::min())
   throw std::invalid_argument("MX FIX requires a positive amount of neutral gas or cation: "+name);
  const double sum=gas+n;
  if(!std::isfinite(sum) || (gas>0 && (sum==gas || sum==n)))
   throw TPNumericalError("Fixed gas amount cannot be represented");
  gas=sum;
  if(row.charge){
   const double z=row.charge,q=z*n;
   if(!std::isfinite(q) || std::fma(z,n,-q)!=0)
    throw TPNumericalError("Fixed charge amount cannot be represented exactly");
   charge.add(q);
  }
  for(size_t e=0;e<element_count;++e){
   const double a=row.atoms[e],part=a*n,next=used[e]+part;
   if(!std::isfinite(a) || a<0 || !std::isfinite(next) || (a>0 && part==0) ||
      (part>0 && used[e]>0 && (next==used[e] || next==part)))
    throw TPNumericalError("Fixed species element amount cannot be represented");
   used[e]=next;
  }
  full.gas_species.push_back(name);
 }
 const double electron_seed=charge.rounded();
 if(!(electron_seed>0))throw std::invalid_argument("Ion MX FIX requires a fixed cation");
 double scale=*std::max_element(free.element_moles.begin(),free.element_moles.end());
 for(const auto& item:fixed)scale=std::max(scale,item.second);
 for(const auto& item:fixed)if(!(item.second/scale>1e-12))
  throw TPNumericalError("MX: количество FIX для "+item.first+" слишком мало для проверки равновесия.");
 for(size_t e=0;e<element_count;++e){
  const double rest=total[e]-used[e],b=free.element_moles[e];
  if(!std::isfinite(total[e]) || rest<0 || !std::isfinite(b) || b<0 ||
     (used[e]>0 && rest==total[e]) || (rest==0)!=(b==0) ||
     std::abs(rest-b)>4*std::numeric_limits<double>::epsilon()*rest)
   throw std::invalid_argument("MX FIX inventory does not match the remaining elements");
 }
 const GasConstraints constraints{free,fixed};
 if(previous)return solve_ion_ideal_tp_once(full,data,nullptr,IonStart::atoms,0,previous,&constraints);
 try {
  return solve_ion_ideal_tp_once(full,data,nullptr,IonStart::atoms,volume,nullptr,&constraints);
 } catch(const std::runtime_error& failure) {
  check(free.budget);
  if(!dynamic_cast<const PhaseRefinementError*>(&failure) && !dynamic_cast<const MXPartitionUnderflow*>(&failure))throw;
  if(volume || std::none_of(full.condensed_groups.begin(),full.condensed_groups.end(),
        [](const auto& group){return group.size()>1;}))throw;
  // A fixed metal can leave an excess of halogen in the unbound
  // inventory. Start near the original salt ratio first. If that
  // estimate is unavailable, try the actual free inventory.
  bool indeterminate=false;
  for(bool estimate_volume:{false,true})for(bool original:{true,false})try {
   auto start=free;
   if(original)start.element_moles=total;
   const auto state=solution_start(std::move(start),data,fixed,electron_seed,estimate_volume);
   return solve_ion_ideal_tp_once(full,data,nullptr,IonStart::atoms,0,&state,&constraints);
  } catch(const MXPhaseIndeterminate&) {
   check(free.budget);
   indeterminate=true;
  } catch(const std::runtime_error&) {
   check(free.budget);
  }
  // An equilibrated trial at the limit of phase stability is more
  // informative to the pressure search than an earlier singular start.
  if(indeterminate)throw MXPhaseIndeterminate();
  throw;
 }
}
IdealTPResult solve_ion_ideal_tp(const IdealTPRequest& free,const std::vector<Species>& data,
                                const std::vector<std::pair<std::string,double>>& fixed,
                                const ElementVector& total) {
 return solve_fixed_ions(free,data,fixed,total,0);
}
IdealTPResult detail::retry_ion_ideal_tp(const IdealTPRequest& free,const std::vector<Species>& data,
                                         const std::vector<std::pair<std::string,double>>& fixed,
                                         const ElementVector& total,const Result& previous) {
 return solve_fixed_ions(free,data,fixed,total,0,&previous);
}
IdealTPResult detail::saturated_ion_solution_tv(const IdealTPRequest& free,const std::vector<Species>& data,
                                                double volume,const std::vector<std::pair<std::string,double>>& fixed,
                                                const ElementVector& total) {
 return solve_fixed_ions(free,data,fixed,total,volume);
}
} // namespace ethermo
