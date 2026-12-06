#include "relaxation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
using Vec = std::vector<double>;
using Mat = std::vector<Vec>;
constexpr double eps = std::numeric_limits<double>::epsilon();
const std::set<std::string> neutral_nasa{
    "O2", "H2", "H2O", "H", "O", "OH", "CO", "CO2", "CH4",
    "N2", "N", "NO", "NO2", "NH3", "N2O", "HNO3", "N2O4", "C2H5OH"
}; // Neutral entries of pinned NASA CEA thermo.inp, not a charge heuristic.

void finite(double x, const char* message) {
    if (!std::isfinite(x)) throw std::runtime_error(message);
}
double checked_add(double a, double b, const char* message) {
    double x = a+b; finite(x,message); return x;
}
double checked_mul(double a, double b, const char* message) {
    double x = a*b; finite(x,message);
    if (a != 0 && b != 0 && x == 0) throw std::runtime_error(message);
    return x;
}
struct Controls {
    unsigned max_attempts{100000};
    std::function<void(const RelaxPoint&)> accepted_observer;
    std::function<bool()> reject_stage;
};
struct DerivativeEvaluation {
    std::vector<double> values;
    std::vector<unsigned> independent_rows;
    double linear_residual{};
    double rcond{};
};
struct Context {
    const RelaxRequest& request;
    std::vector<ElementVector> atoms;
    Vec g, k, initial;
    std::vector<unsigned> basis;
    ElementVector initial_balance{};
    double initial_total{};
};

// Pivoted modified Gram-Schmidt on the rows of A; pivoting and reorthogonalization
// reveal row rank independently of D. The threshold is defined by the plan.
std::vector<unsigned> independent_rows(const std::vector<ElementVector>& atoms) {
    const std::size_t n=atoms.size();
    std::vector<Vec> rows(element_count,Vec(n));
    double infnorm=0;
    std::size_t active_rows=0;
    for (unsigned r=0;r<element_count;++r) {
        double sum=0;
        for (std::size_t i=0;i<n;++i) {
            rows[r][i]=atoms[i][r];
            sum=checked_add(sum,std::abs(rows[r][i]),"Non-finite composition matrix norm");
        }
        infnorm=std::max(infnorm,sum);
        if(sum>0) ++active_rows;
    }
    if (!(infnorm>0)) throw std::runtime_error("Species have no elemental composition");
    const double threshold=64*eps*static_cast<double>(std::max<std::size_t>(4,std::max(active_rows,n)))*infnorm;
    std::array<bool,element_count> used{};
    std::vector<unsigned> basis;
    std::vector<Vec> q;
    for (unsigned pass=0;pass<element_count;++pass) {
        unsigned best=static_cast<unsigned>(element_count); double bestnorm=0; Vec bestrow;
        for (unsigned r=0;r<element_count;++r) if (!used[r]) {
            Vec v=rows[r];
            for (int repeat=0;repeat<2;++repeat) for (const auto& u:q) {
                double d=std::inner_product(v.begin(),v.end(),u.begin(),0.0);
                for (std::size_t i=0;i<n;++i) v[i]-=d*u[i];
            }
            double norm=0; for(double x:v) norm=std::hypot(norm,x);
            finite(norm,"Non-finite rank calculation");
            if(norm>bestnorm) { best=r; bestnorm=norm; bestrow=std::move(v); }
        }
        if(best==element_count || bestnorm<=threshold) break;
        used[best]=true; basis.push_back(best);
        for(double& x:bestrow) x/=bestnorm;
        q.push_back(std::move(bestrow));
    }
    if(basis.empty()) throw std::runtime_error("Composition rank is zero");
    return basis;
}

ElementVector balances(const Context& c, const Vec& n) {
    ElementVector b{};
    for(std::size_t i=0;i<n.size();++i) for(unsigned j=0;j<element_count;++j)
        b[j]=checked_add(b[j],checked_mul(c.atoms[i][j],n[i],"Element amount is unrepresentable"),"Element balance overflow");
    return b;
}
ElementVector residuals(const Context& c, const Vec& n) {
    auto b=balances(c,n);
    for(unsigned j=0;j<element_count;++j) { b[j]-=c.initial_balance[j]; finite(b[j],"Element residual overflow"); }
    return b;
}
void validate_state(const Vec& n) {
    for(double x:n) if(!std::isfinite(x) || !(x>0)) throw std::runtime_error("Non-positive or non-finite stage amount");
}
Vec potentials(const Context& c,const Vec& n) {
    validate_state(n);
    double total=0; for(double x:n) total=checked_add(total,x,"Gas amount overflow");
    const double common=std::log(total)-std::log(c.request.pressure_Pa)+std::log(standard_pressure);
    finite(common,"Non-finite logarithmic pressure term");
    Vec mu(n.size());
    for(std::size_t i=0;i<n.size();++i) {
        mu[i]=c.g[i]+std::log(n[i])-common;
        finite(mu[i],"Non-finite chemical potential");
    }
    return mu;
}
double gibbs_rt(const Context& c,const Vec& n) {
    Vec mu=potentials(c,n); double value=0;
    for(std::size_t i=0;i<n.size();++i)
        value=checked_add(value,checked_mul(n[i],mu[i],"Gibbs contribution unrepresentable"),"Gibbs energy overflow");
    return value;
}

// Complete pivoting is unnecessary here: M is symmetric positive semidefinite;
// partial row pivoting plus the independently computed inverse gives explicit rcond.
Vec solve_matrix(Mat m,Vec b) {
    const std::size_t n=b.size();
    for(std::size_t i=0;i<n;++i) {
        std::size_t pivot=i;
        for(std::size_t j=i+1;j<n;++j) if(std::abs(m[j][i])>std::abs(m[pivot][i])) pivot=j;
        if(!std::isfinite(m[pivot][i]) || m[pivot][i]==0) throw std::runtime_error("Singular weighted constraint matrix");
        std::swap(m[i],m[pivot]); std::swap(b[i],b[pivot]);
        for(std::size_t j=i+1;j<n;++j) {
            double f=m[j][i]/m[i][i]; finite(f,"Non-finite linear elimination");
            for(std::size_t k=i+1;k<n;++k) { m[j][k]-=f*m[i][k]; finite(m[j][k],"Non-finite linear elimination"); }
            b[j]-=f*b[i]; finite(b[j],"Non-finite linear elimination");
        }
    }
    Vec x(n);
    for(std::size_t ii=n;ii-->0;) {
        double v=b[ii]; for(std::size_t j=ii+1;j<n;++j) v-=m[ii][j]*x[j];
        x[ii]=v/m[ii][ii]; finite(x[ii],"Non-finite linear solution");
    }
    return x;
}
DerivativeEvaluation derive(const Context& c,const Vec& n) {
    Vec mu=potentials(c,n), d(n.size()); double maxd=0;
    for(std::size_t i=0;i<n.size();++i) {
        d[i]=checked_mul(c.k[i],n[i],"Mobility times amount is unrepresentable");
        maxd=std::max(maxd,d[i]);
    }
    if(!(maxd>0)) throw std::runtime_error("Singular weighted constraint matrix: all mobilities zero");
    const std::size_t r=c.basis.size(); Mat m(r,Vec(r)); Vec b(r);
    for(std::size_t i=0;i<n.size();++i) {
        const double w=d[i]/maxd;
        if(d[i]>0 && w==0) throw std::runtime_error("Scaled mobility is unrepresentable");
        for(std::size_t j=0;j<r;++j) {
            double a=c.atoms[i][c.basis[j]];
            b[j]+=a*w*mu[i]; finite(b[j],"Weighted RHS overflow");
            for(std::size_t l=0;l<r;++l) { m[j][l]+=a*w*c.atoms[i][c.basis[l]]; finite(m[j][l],"Weighted matrix overflow"); }
        }
    }
    const Vec lambda=solve_matrix(m,b);
    double norm=0, invnorm=0, normx=0, normb=0, residual=0;
    Mat inverse(r,Vec(r));
    for(std::size_t j=0;j<r;++j) {
        Vec e(r); e[j]=1; Vec col=solve_matrix(m,e);
        for(std::size_t i=0;i<r;++i) inverse[i][j]=col[i];
    }
    for(std::size_t i=0;i<r;++i) {
        double row=0, invrow=0, ax=0;
        for(std::size_t j=0;j<r;++j) { row+=std::abs(m[i][j]); invrow+=std::abs(inverse[i][j]); ax+=m[i][j]*lambda[j]; }
        norm=std::max(norm,row); invnorm=std::max(invnorm,invrow);
        normx=std::max(normx,std::abs(lambda[i])); normb=std::max(normb,std::abs(b[i])); residual=std::max(residual,std::abs(ax-b[i]));
    }
    double product=norm*invnorm;
    if(!std::isfinite(product) || !(product>0)) throw std::runtime_error("Cannot estimate weighted matrix conditioning");
    double rcond=1/product;
    if(!std::isfinite(rcond) || rcond<1e-12) throw std::runtime_error("Ill-conditioned weighted constraint matrix (rcond < 1e-12)");
    double denom=norm*normx+normb;
    if(!std::isfinite(denom) || !std::isfinite(residual)) throw std::runtime_error("Cannot evaluate linear residual");
    double relative=denom==0 ? (residual==0 ? 0 : std::numeric_limits<double>::infinity()) : residual/denom;
    if(!std::isfinite(relative) || relative>1e-10) throw std::runtime_error("Linear residual exceeds tolerance");
    Vec result(n.size());
    if(r<n.size()) for(std::size_t i=0;i<n.size();++i) {
        double projection=0;
        for(std::size_t j=0;j<r;++j) projection+=c.atoms[i][c.basis[j]]*lambda[j];
        double delta=mu[i]-projection; finite(delta,"Non-finite projected chemical potential");
        result[i]=-checked_mul(d[i],delta,"Derivative unrepresentable");
    }
    return {result,c.basis,relative,rcond};
}
Context make_context(const RelaxRequest& request,const std::vector<Species>& table,
                     const std::set<std::string>& neutral,bool synthetic_only) {
    if(!std::isfinite(request.temperature_K) || !(request.temperature_K>0) ||
       !std::isfinite(request.pressure_Pa) || !(request.pressure_Pa>0))
        throw std::runtime_error("Temperature and pressure must be finite and positive");
    if(!std::isfinite(request.target_tau) || request.target_tau<0)
        throw std::runtime_error("Conditional tau must be finite and nonnegative");
    if(request.points<2 || request.points>101) throw std::runtime_error("Control point count must be between 2 and 101");
    if(!std::isfinite(request.rtol) || request.rtol<1e-12 || request.rtol>1e-2)
        throw std::runtime_error("Relative tolerance must be between 1e-12 and 1e-2");
    if(request.species.empty()) throw std::runtime_error("At least one gas species is required");
    Context c{request}; std::set<std::string> seen;
    for(const auto& item:request.species) {
        if(!seen.insert(item.name).second) throw std::runtime_error("Duplicate relaxation species: "+item.name);
        if(!std::isfinite(item.amount_mol) || !(item.amount_mol>0) || !std::isfinite(item.mobility) || item.mobility<0)
            throw std::runtime_error("Species amounts must be positive and mobilities nonnegative and finite");
        const Species& s=find_species(table,item.name);
        if(s.condensed || s.charge != 0 || !neutral.count(item.name) || (synthetic_only && !s.synthetic))
            throw std::runtime_error("Species is not an allowed neutral gas: "+item.name);
        for(double a:s.atoms) if(!std::isfinite(a) || a<0) throw std::runtime_error("Invalid elemental composition");
        c.atoms.push_back(s.atoms); c.g.push_back(nasa_properties(s,request.temperature_K).g_rt);
        c.k.push_back(item.mobility); c.initial.push_back(item.amount_mol);
        c.initial_total=checked_add(c.initial_total,item.amount_mol,"Initial gas amount overflow");
    }
    c.basis=independent_rows(c.atoms);
    c.initial_balance=balances(c,c.initial);
    return c;
}
std::vector<double> coordinates(const RelaxRequest& request) {
    std::vector<double> x(request.points);
    if(request.target_tau==0) return x;
    for(unsigned i=1;i<request.points;++i) {
        x[i]=i+1==request.points ? request.target_tau : request.target_tau*(static_cast<double>(i)/(request.points-1));
        if(!std::isfinite(x[i]) || !(x[i]>x[i-1])) throw std::runtime_error("Control coordinates are not representable as distinct values");
    }
    return x;
}
RelaxPoint make_point(const Context& c,unsigned index,double tau,const Vec& n) {
    double grt=gibbs_rt(c,n);
    double gj=checked_mul(checked_mul(grt,gas_constant,"Gibbs energy unrepresentable"),c.request.temperature_K,"Gibbs energy unrepresentable");
    return {index,tau,true,gj,n,residuals(c,n)};
}
Vec midpoint(const Context& c,const Vec& n,double h,const Controls& options,
             std::optional<double>& last_residual) {
    if(!(h>0) || h/2==0) throw std::runtime_error("Midpoint step is unrepresentable");
    if(options.reject_stage && options.reject_stage()) throw std::runtime_error("Test-injected stage rejection");
    auto d1=derive(c,n); last_residual=d1.linear_residual;
    Vec mid(n.size()), out(n.size());
    for(std::size_t i=0;i<n.size();++i) mid[i]=n[i]+checked_mul(h/2,d1.values[i],"Midpoint increment unrepresentable");
    validate_state(mid);
    if(options.reject_stage && options.reject_stage()) throw std::runtime_error("Test-injected stage rejection");
    auto d2=derive(c,mid); last_residual=d2.linear_residual;
    for(std::size_t i=0;i<n.size();++i) out[i]=n[i]+checked_mul(h,d2.values[i],"Step increment unrepresentable");
    validate_state(out); return out;
}
double gibbs_tolerance(const Context& c,double old_g,double new_g) {
    const double scale=std::max({c.initial_total,std::abs(old_g),std::abs(new_g)});
    const double tolerance=64*eps*scale;
    if(!std::isnormal(tolerance)) throw std::runtime_error("Gibbs tolerance cannot be reliably represented");
    return tolerance;
}
void check_invariants(const Context& c,const Vec& n,double old_g,double new_g) {
    const auto res=residuals(c,n);
    for(unsigned j=0;j<element_count;++j) {
        const double b=c.initial_balance[j];
        if(b==0) { if(res[j]!=0) throw std::runtime_error("Zero element balance violated"); }
        else {
            constexpr double balance_tolerance=1e-9+128*eps;
            if(std::numeric_limits<double>::denorm_min()/b>balance_tolerance)
                throw std::runtime_error("Element balance precision is insufficient");
            if(std::abs(res[j])/b>balance_tolerance) throw std::runtime_error("Element balance tolerance exceeded");
        }
    }
    const double tolerance=gibbs_tolerance(c,old_g,new_g);
    if(new_g>old_g && new_g-old_g>tolerance) throw std::runtime_error("Gibbs energy increased beyond numerical tolerance");
}
RelaxResult run_impl(const RelaxRequest& request,const std::vector<Species>& table,
                     const std::set<std::string>& neutral,bool synthetic_only,
                     const Controls& options) {
    Context c=make_context(request,table,neutral,synthetic_only);
    const auto checkpoints=coordinates(request);
    RelaxResult result;
    result.target_tau=request.target_tau; result.temperature_K=request.temperature_K; result.pressure_Pa=request.pressure_Pa;
    result.species=request.species;
    result.warnings={"Tau is a conditional coordinate, not physical time or a physical rate.",
                     "This research model does not reproduce article 32 or validate physical kinetics; local error is not global accuracy."};
    result.trajectory.reserve(checkpoints.size());
    for(unsigned j=0;j<request.points;++j) result.trajectory.push_back({j,checkpoints[j],false,0,{}, {}});
    Vec n=c.initial;
    RelaxPoint initial=make_point(c,0,0,n);
    result.trajectory[0]=initial; result.G_J=initial.G_J;
    if(request.target_tau==0) {
        for(unsigned j=1;j<request.points;++j) { auto p=initial; p.index=j; result.trajectory[j]=std::move(p); }
        result.complete=true; return result;
    }
    auto incomplete=[&](const std::string& reason) {
        result.complete=false; result.diagnostics.reason=reason;
        for(std::size_t i=0;i<n.size();++i) result.species[i].amount_mol=n[i];
        result.element_residuals_mol=residuals(c,n);
        result.G_J=make_point(c,0,result.tau,n).G_J;
        return result;
    };
    Vec atol(n.size());
    for(std::size_t i=0;i<n.size();++i) {
        atol[i]=1e-12*n[i];
        if(!(atol[i]>0) || !std::isfinite(atol[i])) return incomplete("Individual absolute tolerance is unrepresentable");
    }
    try {
        double initial_g=gibbs_rt(c,n);
        (void)gibbs_tolerance(c,initial_g,initial_g);
        result.diagnostics.linear_residual=derive(c,n).linear_residual;
    }
    catch(const std::exception& e) { return incomplete(e.what()); }
    double h=request.target_tau/100;
    if(!(h>0) || !std::isfinite(h)) return incomplete("Initial step is unrepresentable");
    const double hmin=std::max(16*std::numeric_limits<double>::denorm_min(),32*eps*std::abs(request.target_tau));
    unsigned next=1, attempts=0;
    double current_g=gibbs_rt(c,n);
    while(next<request.points) {
        if(attempts>=options.max_attempts) return incomplete("Maximum integration attempts reached");
        double remain=checkpoints[next]-result.tau;
        if(!(remain>0) || !std::isfinite(remain)) return incomplete("Control point advancement is unrepresentable");
        double step=std::min(h,remain);
        bool clipped=step==remain;
        if(!(step>0) || result.tau+step==result.tau) return incomplete("Conditional step does not advance representably");
        if(clipped && result.tau+step!=checkpoints[next]) return incomplete("Control point step is not representable exactly");
        if(step<hmin && !clipped) return incomplete("Minimum conditional step reached");
        ++attempts;
        double error=std::numeric_limits<double>::infinity(), next_g=0;
        Vec half;
        std::string failure;
        try {
            Vec full=midpoint(c,n,step,options,result.diagnostics.linear_residual);
            Vec first=midpoint(c,n,step/2,options,result.diagnostics.linear_residual);
            half=midpoint(c,first,step/2,options,result.diagnostics.linear_residual);
            error=0;
            for(std::size_t i=0;i<n.size();++i) {
                double scale=atol[i]+request.rtol*std::max(std::abs(n[i]),std::abs(half[i]));
                if(!(scale>0) || !std::isfinite(scale)) throw std::runtime_error("Error tolerance is unrepresentable");
                double difference=half[i]-full[i]; finite(difference,"Step error is unrepresentable");
                double e=std::abs(difference)/3/scale; finite(e,"Step error is unrepresentable");
                error=std::max(error,e);
            }
            next_g=gibbs_rt(c,half);
            check_invariants(c,half,current_g,next_g);
            (void)make_point(c,0,result.tau,half); // Check G in output units before acceptance.
            if(error>1) failure="Local step error exceeds tolerance";
        } catch(const std::exception& e) { failure=e.what(); }
        if(!failure.empty()) {
            ++result.diagnostics.rejected_steps;
            double factor=std::isfinite(error) && error>1 ? std::max(0.1,std::min(0.5,0.9*std::pow(error,-1.0/3))) : 0.5;
            h=step*factor;
            if(!(h>0) || h<hmin || result.tau+h==result.tau) return incomplete("Step rejected: "+failure+"; minimum step reached");
            continue;
        }
        n=std::move(half); current_g=next_g;
        result.tau=clipped ? checkpoints[next] : result.tau+step;
        ++result.diagnostics.accepted_steps;
        auto state=make_point(c,0,result.tau,n);
        if(options.accepted_observer) options.accepted_observer(state);
        if(clipped) { state.index=next; result.trajectory[next]=state; ++next; }
        const double factor=error==0 ? 2 : std::max(0.2,std::min(2.0,0.9*std::pow(error,-1.0/3)));
        h=step*factor;
        if(!std::isfinite(h)) h=request.target_tau-result.tau;
    }
    result.complete=true;
    for(std::size_t i=0;i<n.size();++i) result.species[i].amount_mol=n[i];
    result.element_residuals_mol=residuals(c,n); result.G_J=make_point(c,0,result.tau,n).G_J;
    return result;
}
} // namespace

#ifndef ETHERMO_RELAXATION_TESTING
RelaxResult conditional_relaxation(const RelaxRequest& request) {
    return run_impl(request,nasa_species(),neutral_nasa,false,{});
}
#else
namespace relaxation_test {
RelaxResult run(const RelaxRequest& request,const std::vector<SyntheticSpecies>& data,const Options& options) {
    std::vector<Species> table; std::set<std::string> neutral;
    for(const auto& x:data) { table.push_back(x.species); if(x.neutral) neutral.insert(x.species.name); }
    Controls controls{options.max_attempts,options.accepted_observer,options.reject_stage};
    return run_impl(request,table,neutral,true,controls);
}
Derivative derivative(const RelaxRequest& request,const std::vector<SyntheticSpecies>& data) {
    std::vector<Species> table; std::set<std::string> neutral;
    for(const auto& x:data) { table.push_back(x.species); if(x.neutral) neutral.insert(x.species.name); }
    Context c=make_context(request,table,neutral,true);
    const auto value=derive(c,c.initial);
    return {value.values,value.independent_rows,value.linear_residual,value.rcond};
}
} // namespace relaxation_test
#endif // ETHERMO_RELAXATION_TESTING
} // namespace ethermo
