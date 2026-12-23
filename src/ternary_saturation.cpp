#include "condensed_tv.hpp"
#include "centered_determinant.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace ethermo::detail {
namespace {
using Triple=std::array<double,3>;
using Index=std::size_t;
constexpr auto none=std::numeric_limits<Index>::max();
constexpr double infinity=std::numeric_limits<double>::infinity();

double dot(const Triple& a,const Triple& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Triple cross(const Triple& a,const Triple& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double log_sum(double a,double b) {
    if(a<b)std::swap(a,b);
    return b==-infinity ? a : a+std::log1p(std::exp(b-a));
}

// Subtract signed projected amounts only after their logarithms have
// been combined. This keeps the sign of a very small third phase.
double projected_remainder(double total,double plus,double minus,double scale) {
    double left=minus+scale,right=plus+scale;
    if(total>0)left=log_sum(left,std::log(total));
    if(total<0)right=log_sum(right,std::log(-total));
    if(left==right)return 0;
    return left>right ? -std::exp(left)*std::expm1(right-left)
                      : std::exp(right)*std::expm1(left-right);
}

struct Vapor {
    double log_z{},charge{};
    Triple mean{};
    double positive{-infinity},negative{-infinity};
};

// A gas confined to monatomic species has a known total amount, even
// when some atoms are ionized. Eliminate its element potential at fixed
// volume, keeping its ions in the common charge equation.
struct Carrier {
    Index position;
    double log_atoms;
    double neutral=-infinity,positive=-infinity,negative=-infinity;
    double potential(double q,double scale) const {
        return log_atoms-scale-log_sum(neutral,log_sum(positive+q,negative-q));
    }
};

// At fixed pressure the unknown scale is V P0/(R T). Use the current
// gas amount to update it, accelerating only in the same direction.
struct PressureIteration {
    double previous{},last_error{};
    bool advance(double& log_scale,double error) {
        double step=error;
        if(last_error!=0 && error!=last_error) {
            const double secant=error*(log_scale-previous)/(last_error-error);
            if(secant*error>0 && std::abs(secant)<2)step=secant;
        }
        previous=log_scale;
        last_error=error;
        log_scale+=step;
        return std::isfinite(log_scale) && log_scale!=previous;
    }
};

struct Search {
    const Request& req;
    PhaseCandidates gases,solids;
    unsigned limit;
    Triple feed{};
    std::vector<Triple> gas_atoms,solid_atoms;
    std::vector<double> weights;
    unsigned iterations{};
    double log_scale{},log_max_gas{};
    std::vector<Carrier> carriers;
    std::vector<Index> carrier_id;
    Index eliminated{none};
    Triple difference_error{},product_error{};

    double feed_projection(const Triple& a,const Triple& b) const {
        if(eliminated==none)return exact_centered_determinant(feed,a,b);
        return exact_centered_determinant(feed,a,b,{difference_error,product_error});
    }

    bool at_volume() const {return req.volume_m3.has_value() || !carriers.empty();}

    double charge_balance(double plus,double minus) const {
        const double initial=std::isfinite(plus) && std::isfinite(minus) ? (minus-plus)*.5 : 0.;
        if(carriers.empty())return initial;
        const auto balance=[&](double q) {
            check();
            double p=plus+q,n=minus-q;
            for(const auto& carrier:carriers) {
                const double mu=carrier.potential(q,log_scale);
                p=log_sum(p,carrier.positive+mu+q);
                n=log_sum(n,carrier.negative+mu-q);
            }
            return p-n;
        };
        // The positive population increases with q and the negative
        // population decreases. Near a trace use the log ratio directly.
        double lo=initial,hi=initial;
        const double value=balance(initial);
        if(std::abs(value)<1e-12)return initial;
        for(double step=1;;step*=2) {
            if(!std::isfinite(step))throw TPNumericalError("Carrier charge could not be bracketed");
            if(value<0)hi=initial+step;
            else lo=initial-step;
            const double trial=balance(value<0?hi:lo);
            if((value<0 && trial>=0) || (value>0 && trial<=0))break;
        }
        for(;;) {
            const double mid=.5*lo+.5*hi;
            const double f=balance(mid);
            if(std::abs(f)<1e-12 || mid==lo || mid==hi)return mid;
            if(f<0)lo=mid;
            else hi=mid;
        }
    }

    void check() const {
        if(req.budget)req.budget->checkpoint();
    }

    // Form the scalar triple products before rounding. In particular a
    // vapor molecule parallel to an active phase contributes exactly zero.
    std::vector<double> projection(const Triple& a,const Triple& b) const {
        std::vector<double> out;
        out.reserve(gas_atoms.size());
        for(const auto& atoms:gas_atoms) {
            check();
            out.push_back(exact_centered_determinant(atoms,a,b));
        }
        return out;
    }

    // Charges here are restricted to +/-1, so a single potential balances
    // both partition sums. Project each molecule before summing: subtracting
    // mean atom counts instead would lose a small excess in the vapor.
    Vapor vapor(const Triple& lambda,const std::vector<double>& coefficients) {
        check();
        ++iterations;
        Vapor out;
        double plus=-infinity,minus=-infinity;
        for(Index s=0;s<gas_atoms.size();++s) {
            if((s&31)==0)check();
            const double w=dot(lambda,gas_atoms[s])-gases.g_rt[s];
            weights[s]=w;
            if(!carrier_id.empty() && carrier_id[s]!=none)continue;
            const auto charge=gases.species[s]->charge;
            if(charge>0)plus=log_sum(plus,w);
            if(charge<0)minus=log_sum(minus,w);
        }
        if(req.ionized)out.charge=charge_balance(plus,minus);
        out.log_z=-infinity;
        for(Index s=0;s<gas_atoms.size();++s) {
            if((s&31)==0)check();
            if(!carrier_id.empty() && carrier_id[s]!=none)
                weights[s]+=carriers[carrier_id[s]].potential(out.charge,log_scale);
            const double w=weights[s]+=out.charge*gases.species[s]->charge;
            out.log_z=log_sum(out.log_z,w);
            const double p=coefficients[s];
            if(p>0)out.positive=log_sum(out.positive,w+std::log(p));
            if(p<0)out.negative=log_sum(out.negative,w+std::log(-p));
        }
        for(Index s=0;s<gas_atoms.size();++s) {
            if((s&31)==0)check();
            const double fraction=std::exp(weights[s]-out.log_z);
            for(Index e=0;e<3;++e)out.mean[e]+=fraction*gas_atoms[s][e];
        }
        return out;
    }

    bool stable_single(Index k,const SaturationCandidate& state) const {
        const auto& mu=state.potentials;
        const Triple lambda{mu[0],mu[1],mu[2]};
        for(Index j=0;j<solid_atoms.size();++j) {
            check();
            if(j!=k && j!=eliminated && !(solids.g_rt[j]-dot(lambda,solid_atoms[j])>1e-10))return false;
        }
        return true;
    }

    // At fixed V, near the composition of a single compound, solve two
    // log balances on its saturation plane. Even a one-ULP difference
    // in the feed can be large relative to the remaining vapor.
    std::optional<SaturationCandidate> congruent(Index k,const SaturationCandidate* previous=nullptr) {
        const auto& a=solid_atoms[k];
        // Eliminating a disjoint salt can leave an exactly zero inventory
        // in one direction. Its signed vapor balance is still independent.
        Index p=0;
        if(!(a[0]>0 && a[1]>0 && a[2]>0)) {
            if(eliminated==none)return {};
            Index zeros=0;
            for(Index e=0;e<3;++e) {
                if(a[e]>0)p=e;
                else if(a[e]==0 && feed[e]==0)++zeros;
                else return {};
            }
            if(zeros!=1)return {};
        }
        const Index q=(p+1)%3,r=(p+2)%3;
        // A feed parallel to the solid except for one element can
        // have a macroscopic excess or only a rounding remainder. Keep
        // that element out of the other balance in both cases.
        Triple excess{};
        if(!carriers.empty())for(Index e=0;e<3;++e) {
            Triple unit{};
            unit[e]=1;
            Triple normal{};
            normal[(e+2)%3]=1;
            if(feed_projection(a,unit)==0 && feed_projection(a,normal)>0) {
                excess=unit;
                break;
            }
        }
        const bool enriched=excess!=Triple{};
        const double total=feed[p]/a[p];
        for(Index e=0;!enriched && e<3;++e) {
            if(e==p || a[e]==0)continue;
            const double n=feed[e]/a[e];
            if(std::nextafter(std::nextafter(n,total),total)!=total)return {};
        }
        if(iterations>=limit)return {};
        // A single-phase trial can stagnate when a trace of another
        // phase is required. Leave trials for the independent pairs.
        const unsigned stop=enriched && solid_atoms.size()>1 ?
            iterations+(limit-iterations)/2 : limit;
        if(stop==iterations)return {};
        double x=solids.g_rt[k]/(a[0]+a[1]+a[2]),y=x;
        Triple axis{},alternative{};
        axis[r]=1;
        alternative[q]=-1;
        auto d1=projection(a,axis);
        const auto other=projection(a,alternative);
        // Eliminate the most abundant independent gas from the second
        // equation. Otherwise both balances can lose the same trace.
        vapor({x,x,x},d1);
        Index anchor=none;
        for(Index s=0;s<gas_atoms.size();++s) {
            check();
            if((d1[s]!=0 || other[s]!=0) && (anchor==none || weights[s]>weights[anchor]))anchor=s;
        }
        if(anchor==none)return {};
        const Triple& direction=enriched ? excess : gas_atoms[anchor];
        if(exact_centered_determinant(direction,a,axis)==0) {axis=alternative;d1=other;}
        const auto d2=projection(a,direction);
        // Keep the projection fixed but start the pressure correction
        // from the last saturation point on this same plane.
        if(previous) {
            x=previous->potentials[q];
            y=previous->potentials[r];
        }
        const double target1=feed_projection(a,axis);
        const double target2=feed_projection(a,direction);
        const auto balance=[&](const Vapor& gas,double target) {
            double plus=gas.positive,minus=gas.negative;
            if(target>0)minus=log_sum(minus,std::log(target)-log_scale);
            if(target<0)plus=log_sum(plus,std::log(-target)-log_scale);
            return plus-minus;
        };
        const auto point=[&](double x,double y) {
            Triple lambda{};
            lambda[p]=(solids.g_rt[k]-a[q]*x-a[r]*y)/a[p];
            lambda[q]=x;
            lambda[r]=y;
            return lambda;
        };
        const auto equations=[&](double x,double y) {
            const auto lambda=point(x,y);
            const auto p=vapor(lambda,d1),q=vapor(lambda,d2);
            return std::array<double,2>{balance(p,target1),balance(q,target2)};
        };
        const double h=std::cbrt(std::numeric_limits<double>::epsilon());
        while(stop-iterations>=2) {
            const auto f=equations(x,y);
            if(!std::isfinite(f[0]) || !std::isfinite(f[1]))return {};
            const double norm=std::max(std::abs(f[0]),std::abs(f[1]));
            // At prescribed P these balances feed a 1e-12 outer pressure
            // iteration. A looser inner tolerance can make it oscillate.
            if(norm<(at_volume()?1e-11:2e-13)) {
                if(iterations==stop)return {};
                const auto lambda=point(x,y);
                const auto gas=vapor(lambda,d1);
                const double log_n=gas.log_z+log_scale;
                const double solid=total-std::exp(log_n)*gas.mean[p]/a[p];
                if(!(solid>0))return {};
                SaturationCandidate result{{lambda.begin(),lambda.end()},log_n,gas.charge,{{k,solid}},iterations};
                // At fixed pressure the current volume is only a trial.
                // Test competing phases once the pressure is reproduced.
                if(at_volume() && !stable_single(k,result))return {};
                return result;
            }
            if(stop-iterations<4)return {};
            const double dx=h*(1+std::abs(x)),dy=h*(1+std::abs(y));
            const auto fx=equations(x+dx,y),fy=equations(x,y+dy);
            const double ax=(fx[0]-f[0])/dx,ay=(fy[0]-f[0])/dy;
            const double bx=(fx[1]-f[1])/dx,by=(fy[1]-f[1])/dy;
            const double det=ax*by-ay*bx;
            if(det==0 || !std::isfinite(det))return {};
            const double sx=(ay*f[1]-by*f[0])/det,sy=(bx*f[0]-ax*f[1])/det;
            bool accepted=false;
            for(double scale=1;stop-iterations>=2;scale*=.5) {
                const double tx=x+scale*sx,ty=y+scale*sy;
                if((tx==x && ty==y) || !std::isfinite(tx) || !std::isfinite(ty))break;
                const auto trial=equations(tx,ty);
                if(std::max(std::abs(trial[0]),std::abs(trial[1]))<norm) {
                    x=tx;y=ty;accepted=true;break;
                }
            }
            if(!accepted)return {};
        }
        return {};
    }

    // A nearly stoichiometric ternary feed can leave just a trace of
    // vapor over a single solid. At fixed P the bulk feed is a poor
    // estimate of its amount. Start from the excess perpendicular to
    // the solid, then solve the two fixed-volume balances at every step.
    std::optional<SaturationCandidate> trace_vapor() {
        const double log_p=log_scale;
        for(Index k=0;k<solid_atoms.size() && iterations<limit;++k) {
            check();
            const auto& a=solid_atoms[k];
            if(!(a[0]>0 && a[1]>0 && a[2]>0))continue;
            double excess=0;
            for(Index e=0;e<3;++e) {
                Triple unit{};
                unit[e]=1;
                excess=std::max(excess,std::abs(feed_projection(a,unit)));
            }
            // With no independent excess, pressure alone cannot fix n_g.
            if(excess==0)continue;
            log_scale=std::log(excess)-log_p;
            PressureIteration pressure;
            std::optional<SaturationCandidate> trial;
            while(iterations<limit) {
                trial=congruent(k,trial?&*trial:nullptr);
                if(!trial)break;
                const double error=trial->log_gas_moles-log_scale-log_p;
                if(std::abs(error)<1e-12) {
                    if(!stable_single(k,*trial))break;
                    return trial;
                }
                if(!pressure.advance(log_scale,error))break;
            }
        }
        return {};
    }

    // Two independent active solids impose two equations on the three
    // potentials. On their line the remaining solid inequalities are
    // just lower/upper bounds. A third solid can occur only at an endpoint.
    std::optional<SaturationCandidate> pair(Index a,Index b,bool allow_condensed=false) {
        const auto& u=solid_atoms[a];
        const auto& v=solid_atoms[b];
        auto d=cross(u,v);
        const double norm2=dot(d,d);
        if(!(norm2>0))return {};
        const auto first=cross(v,d),second=cross(d,u);
        Triple origin{};
        for(Index e=0;e<3;++e)
            origin[e]=(solids.g_rt[a]*first[e]+solids.g_rt[b]*second[e])/norm2;
        double target=feed_projection(u,v);
        const bool reversed=target<0;
        if(reversed) {
            for(auto& x:d)x=-x;
            target=-target;
        }
        // Only a feed exactly in the span of both solution components
        // can be gas-free. Never erase even a sub-ulp signed excess.
        const bool condensed=allow_condensed && !at_volume() && target==0;
        if(!at_volume() && !(target>0) && !condensed)return {};
        double lo=-infinity,hi=infinity;
        Index lower=none,upper=none;
        for(Index k=0;k<solid_atoms.size();++k) {
            if((k&31)==0)check();
            if(k==a || k==b || k==eliminated)continue;
            const double slope=exact_centered_determinant(solid_atoms[k],u,v)*(reversed?-1.:1.);
            // The minimum may lie beyond a competing solid's stability
            // limit. Keep the end of the admissible line strictly inside
            // all inactive inequalities for the gas-free certificate.
            const double rhs=solids.g_rt[k]-dot(origin,solid_atoms[k])-(condensed ? 1.01e-8 : 0.);
            if(slope==0 && rhs<=1e-10)return {};
            if(slope>0 && rhs/slope<hi) {hi=rhs/slope;upper=k;}
            if(slope<0 && rhs/slope>lo) {lo=rhs/slope;lower=k;}
        }
        if(!(lo<hi))return {};
        auto coefficients=projection(u,v);
        if(reversed)for(auto& p:coefficients)p=-p;
        auto point=[&](double t) {
            Triple lambda{};
            for(Index e=0;e<3;++e)lambda[e]=origin[e]+t*d[e];
            return lambda;
        };
        auto candidate=[&](double t,Index c)->std::optional<SaturationCandidate> {
            if(iterations>=limit)return {};
            const auto lambda=point(t);
            for(Index k=0;k<solid_atoms.size();++k) {
                if((k&31)==0)check();
                if(k==a || k==b || k==c || k==eliminated)continue;
                if(!(solids.g_rt[k]-dot(lambda,solid_atoms[k])>1e-10))return {};
            }
            const auto gas=vapor(lambda,coefficients);
            double log_n=log_scale+gas.log_z;
            const bool gas_free=condensed || (!at_volume() && c!=none);
            if(gas_free) {
                if(!(gas.log_z<log_scale-1e-8))return {};
                log_n=-infinity;
            } else if(!at_volume()) {
                if(std::abs(gas.log_z-log_scale)>1e-10 || !(gas.positive>gas.negative))return {};
                const double excess=gas.positive+std::log(-std::expm1(gas.negative-gas.positive));
                log_n=std::log(target)+gas.log_z-excess;
            }
            if(eliminated!=none && c==none) {
                // At fixed P the gas amount determines V P0/(RT) only
                // after the projected inventory has been balanced.
                const double gas_scale=at_volume() ? log_scale : log_n-gas.log_z;
                const double required=target>0 ? std::log(target)-gas_scale : -infinity;
                if(!(std::abs(gas.positive-log_sum(gas.negative,required))<=1e-10))return {};
            }
            const double n=std::exp(log_n);
            if((!gas_free && !(n>0)) || !std::isfinite(n))return {};
            Triple remainder{};
            for(Index e=0;e<3;++e)remainder[e]=feed[e]-n*gas.mean[e];
            SaturationCandidate result;
            if(c!=none) {
                // Project the vapor before subtracting it from the feed.
                // A trace can be below one ULP of each bulk quantity.
                const double z=(gas_free ? target : projected_remainder(target,gas.positive,gas.negative,log_scale))
                              /(exact_centered_determinant(solid_atoms[c],u,v)*(reversed?-1.:1.));
                if(!(z>0))return {};
                result.solids.emplace_back(c,z);
                for(Index e=0;e<3;++e)remainder[e]-=z*solid_atoms[c][e];
            }
            // Eliminate the leading independent gas before subtracting
            // vapor from the feed. Even at fixed P a trace solid can be
            // much smaller than the excess carried by this gas.
            Triple third=c==none ? d : solid_atoms[c];
            if(c==none && (target>0 || eliminated!=none)) {
                double largest=-infinity;
                for(Index j=0;j<weights.size();++j)if(coefficients[j]!=0) {
                    check();
                    const double term=weights[j]+std::log(std::abs(coefficients[j]));
                    if(term>largest) {largest=term;third=gas_atoms[j];}
                }
            }
            const auto quantity=[&](const Triple& phase,const Triple& other) {
                if(gas_free)return feed_projection(other,third)/exact_centered_determinant(phase,other,third);
                const auto projected=projection(other,third);
                double plus=-infinity,minus=-infinity;
                for(Index j=0;j<weights.size();++j) {
                    if((j&31)==0)check();
                    const double p=projected[j];
                    if(p>0)plus=log_sum(plus,weights[j]+std::log(p));
                    if(p<0)minus=log_sum(minus,weights[j]+std::log(-p));
                }
                const double total=feed_projection(other,third);
                return projected_remainder(total,plus,minus,log_n-gas.log_z)/exact_centered_determinant(phase,other,third);
            };
            const double x=quantity(u,v),y=quantity(v,u);
            if(!(x>0 && y>0))return {};
            for(Index e=0;e<3;++e) {
                double scale=feed[e];
                if(scale==0) {
                    // Opposite signs after projection can give a zero
                    // total. Compare the residual to the participating
                    // trace amounts, never to the original bulk salt.
                    scale=std::abs(x*u[e])+std::abs(y*v[e]);
                    if(c!=none)scale+=std::abs(result.solids.front().second*solid_atoms[c][e]);
                    for(Index i=0;i<weights.size();++i) {
                        if((i&31)==0)check();
                        scale+=std::exp(weights[i]+log_n-gas.log_z)*std::abs(gas_atoms[i][e]);
                    }
                    if(!std::isfinite(scale))return {};
                }
                if(!(std::abs(remainder[e]-x*u[e]-y*v[e])<=1e-11*scale))return {};
            }
            result.solids.emplace_back(a,x);
            result.solids.emplace_back(b,y);
            result.potentials.assign(lambda.begin(),lambda.end());
            result.log_gas_moles=log_n;
            result.charge_potential=gas.charge;
            result.iterations=iterations;
            return result;
        };
        // At fixed P an excess can enter a third condensate instead
        // of a vapor. With the projection oriented towards positive
        // inventory, only the upper bound has the required sign.
        if(allow_condensed && !at_volume() && target>0 && upper!=none)
            if(auto result=candidate(hi,upper))return result;
        if(at_volume()) {
            if(lower!=none)if(auto result=candidate(lo,lower))return result;
            if(upper!=none)if(auto result=candidate(hi,upper))return result;
        }
        // At fixed V the projected vapor balance is monotone. At fixed
        // P log Z is convex: only its increasing branch can have the
        // positive projected inventory chosen above.
        const auto compare=[&](double t) {
            const auto gas=vapor(point(t),coefficients);
            // Along the saturation line, the sign of the projected
            // neutral vapor inventory is the sign of d(log Z)/dt.
            // Seek its minimum for the gas-free stability test.
            if(!at_volume() && !condensed) {
                // A constant vapor pressure from the other elements can
                // already exceed P, even as the positive projection tends
                // to zero. A root there could never carry this inventory.
                if(gas.positive<=gas.negative ||
                   gas.positive-gas.log_z<std::log(target)-log_max_gas)return -1;
                return gas.log_z<log_scale ? -1 : gas.log_z>log_scale ? 1 : 0;
            }
            const double required=target>0 ? std::log(target)-log_scale : -infinity;
            const double rhs=log_sum(gas.negative,required);
            return gas.positive<rhs ? -1 : gas.positive>rhs ? 1 : 0;
        };
        double left=std::clamp(0.,lo,hi),right=left;
        if(iterations>=limit)return {};
        const int initial=compare(left);
        if(initial==0)return candidate(left,none);
        for(double delta=1;;delta*=2) {
            if(iterations>=limit || !std::isfinite(delta))return {};
            if(initial<0) {
                if(right==hi)return condensed ? candidate(hi,none) : std::nullopt;
                right=std::min(hi,left+delta);
            } else {
                if(left==lo)return condensed ? candidate(lo,none) : std::nullopt;
                left=std::max(lo,right-delta);
            }
            const double t=initial<0 ? right : left;
            const int side=compare(t);
            if(side==0)return candidate(t,none);
            if(side!=initial)break;
        }
        while(iterations<limit) {
            const double mid=.5*left+.5*right;
            if(mid==left || mid==right) {
                if(auto result=candidate(left,none))return result;
                return candidate(right,none);
            }
            const int side=compare(mid);
            if(side==0)return candidate(mid,none);
            if(side<0)left=mid;
            else right=mid;
        }
        return {};
    }
};
} // namespace

std::vector<int> coupled_phase_elements(const Request& req,const std::vector<int>& active,
        PhaseCandidates gases,PhaseCandidates solids) {
    std::vector<int> coupled;
    for(int e:active) {
        if(req.budget)req.budget->checkpoint();
        bool independent=std::none_of(solids.species.begin(),solids.species.end(),
                 [e](const Species* s){return s->atoms[e]!=0;});
        bool neutral=false;
        if(independent)for(const auto* s:gases.species) {
            if(req.budget)req.budget->checkpoint();
            if(s->atoms[e]==0)continue;
            if(s->atoms[e]!=1 || std::any_of(active.begin(),active.end(),[&](int k){
                    return k!=e && s->atoms[k]!=0;
                })) {independent=false;break;}
            if(!s->charge)neutral=true;
        }
        if(!independent || !neutral)coupled.push_back(e);
    }
    return coupled;
}

std::optional<SaturationCandidate> ternary_saturation(const Request& req,const std::vector<int>& active,
        PhaseCandidates gases,PhaseCandidates solids,unsigned limit,bool project_solid,
        std::optional<std::size_t> binary_first) {
    if(active.size()<3 || solids.species.empty() || !req.fixed_species.empty() || !limit)return {};
    const auto coupled=active.size()==3 ? active : coupled_phase_elements(req,active,gases,solids);
    if(coupled.size()!=(project_solid ? 4u : 3u))return {};
    std::vector<double> gas_g,solid_g;
    Search search{req,{gases.species,project_solid ? gas_g : gases.g_rt},
                      {solids.species,project_solid ? solid_g : solids.g_rt},limit};
    Index pivot=none;
    std::vector<Index> remaining;
    if(project_solid) {
        remaining=saturation_order(req,coupled,gases,solids,search.iterations,limit);
        if(remaining.empty())return {};
        // Eliminate one saturated phase A with a unit coefficient for p.
        // Since a_A.lambda=g_A, each remaining species i has reduced
        // column a_i - a_ip a_A and reduced cost g_i - a_ip g_A.
        // Prefer a strictly positive reduced inventory. A stoichiometric
        // pair of disjoint salts needs one exact zero (e.g. Cl - K).
        for(bool allow_zero:{false,true}) {
            for(Index i:{remaining[0],remaining[1]}) {
                const auto& a=solids.species[i]->atoms;
                for(int p:coupled)if(a[p]==1 && std::all_of(coupled.begin(),coupled.end(),[&](int e){
                    return e==p || req.element_moles[e]>a[e]*req.element_moles[p] ||
                           (allow_zero && std::fma(-a[e],req.element_moles[p],req.element_moles[e])==0);
                })) {
                    pivot=p;
                    search.eliminated=i;
                    break;
                }
                if(pivot!=none)break;
            }
            if(pivot!=none)break;
        }
        if(pivot==none)return {};
        remaining.erase(std::find(remaining.begin(),remaining.end(),search.eliminated));
        const auto reduce=[&](PhaseCandidates phases,std::vector<double>& costs) {
            for(Index i=0;i<phases.species.size();++i) {
                search.check();
                costs.push_back(phases.g_rt[i]-phases.species[i]->atoms[pivot]*solids.g_rt[search.eliminated]);
            }
        };
        reduce(gases,gas_g);
        reduce(solids,solid_g);
    }
    std::vector<Index> core;
    double carrier_moles=0;
    for(Index j=0;j<active.size();++j) {
        const auto e=active[j];
        search.check();
        if(project_solid && static_cast<Index>(e)==pivot)continue;
        if(std::find(coupled.begin(),coupled.end(),e)!=coupled.end()) {
            core.push_back(j);
            continue;
        }
        Carrier c{j,std::log(req.element_moles[e])};
        if(search.carrier_id.empty())search.carrier_id.assign(gases.species.size(),none);
        for(Index i=0;i<gases.species.size();++i) {
            search.check();
            const auto& s=*gases.species[i];
            if(s.atoms[e]==0)continue;
            auto& w=s.charge>0 ? c.positive : s.charge<0 ? c.negative : c.neutral;
            w=log_sum(w,-gases.g_rt[i]);
            search.carrier_id[i]=search.carriers.size();
        }
        carrier_moles+=req.element_moles[e];
        search.carriers.push_back(c);
    }
    search.log_scale=req.volume_m3 ?
        std::log(*req.volume_m3)+std::log(standard_pressure)-std::log(gas_constant)-std::log(req.temperature_K) :
        std::log(req.pressure_Pa)-std::log(standard_pressure);
    const auto select=[&](const ElementVector& atoms) {
        Triple result{};
        for(Index j=0;j<3;++j) {
            const auto e=active[core[j]];
            result[j]=atoms[e];
            if(project_solid)result[j]-=atoms[pivot]*solids.species[search.eliminated]->atoms[e];
        }
        return result;
    };
    search.feed=select(req.element_moles);
    if(project_solid)for(Index j=0;j<3;++j) {
        // The pivot guarantees b[e] >= used. FastTwoSum and FMA retain
        // both low parts of b[e] - a[e]*b[p] for the signed balances.
        const auto e=active[core[j]];
        const double a=solids.species[search.eliminated]->atoms[e];
        const double used=a*req.element_moles[pivot];
        search.difference_error[j]=(req.element_moles[e]-search.feed[j])-used;
        search.product_error[j]=-std::fma(a,req.element_moles[pivot],-used);
    }
    for(const auto* phase:solids.species) {
        search.check();
        search.solid_atoms.push_back(select(phase->atoms));
    }
    double fewest=infinity;
    for(const auto* gas:gases.species) {
        search.check();
        if(gas->charge>1 || gas->charge< -1)return {};
        const auto atoms=select(gas->atoms);
        double count=0;
        for(int e:active)count+=gas->atoms[e];
        if(count>0)fewest=std::min(fewest,count);
        search.gas_atoms.push_back(atoms);
    }
    // The total gas cannot exceed the number of atoms divided by the
    // smallest molecular atom count, plus at most one electron per ion.
    // Use original atom counts. A projected column may contain negative terms.
    if(!search.at_volume()) {
        if(!std::isfinite(fewest))return {};
        double inventory=0;
        for(int e:active)inventory+=req.element_moles[e];
        search.log_max_gas=std::log(inventory)-std::log(fewest)+std::log(2.);
    }
    search.weights.resize(gases.species.size());
    const auto locate=[&]() -> std::optional<SaturationCandidate> {
        if(project_solid) {
            // A second independent solid may occur only in traces. Its
            // amount comes from the projected vapor, not a bulk difference.
            for(Index j=1;j<remaining.size() && j<=limit;++j) {
                search.check();
                if(search.iterations>=limit)return {};
                if(auto result=search.pair(remaining[0],remaining[j]))return result;
            }
            // The eliminated phase and just one more solid may account
            // for the entire bulk inventory, leaving only vapor traces.
            if(search.at_volume())return search.congruent(remaining[0]);
            return {};
        }
        if(search.at_volume())for(Index k=0;k<solids.species.size();++k) {
            search.check();
            if(auto result=search.congruent(k))return result;
        }
        unsigned pairs=0;
        for(Index a=0;a<solids.species.size();++a)for(Index b=0;b<a;++b) {
            search.check();
            if(search.iterations>=limit || pairs++>=limit)return {};
            if(auto result=search.pair(a,b,binary_first==b && a==b+1))return result;
        }
        return {};
    };
    // Even without a carrier the projected solution still needs its
    // fourth potential and the amount of the eliminated solid below.
    if(search.carriers.empty() && !project_solid) {
        auto result=locate();
        if(result || search.at_volume())return result;
        return search.trace_vapor();
    }

    // At fixed pressure the carriers alone set a lower bound on volume.
    // Balance at fixed volume and use the actual gas amount to update it.
    // Reuse the active phases first. Each trial still checks every phase.
    const double log_p=req.volume_m3?0.:search.log_scale;
    if(!req.volume_m3 && !search.carriers.empty())search.log_scale=std::log(carrier_moles)-log_p;
    std::optional<SaturationCandidate> state;
    PressureIteration pressure;
    while(search.iterations<limit) {
        search.check();
        std::optional<SaturationCandidate> next;
        if(state) {
            const auto& phases=state->solids;
            const auto n=phases.size();
            if(n==1)next=search.congruent(phases.front().first);
            else next=search.pair(phases[n-2].first,phases[n-1].first);
        }
        if(!next)next=locate();
        if(!next)return {};
        state=std::move(next);
        const double error=state->log_gas_moles-search.log_scale-log_p;
        if(req.volume_m3 || search.carriers.empty() || std::abs(error)<1e-12) {
            std::vector<double> potentials(active.size());
            for(Index j=0;j<3;++j)potentials[core[j]]=state->potentials[j];
            for(const auto& carrier:search.carriers)
                potentials[carrier.position]=carrier.potential(state->charge_potential,search.log_scale);
            if(project_solid) {
                const auto k=search.eliminated;
                const double gas_scale=search.at_volume() ? search.log_scale : state->log_gas_moles-log_p;
                double mu=solids.g_rt[k],amount=req.element_moles[pivot];
                for(Index j:core)mu-=potentials[j]*solids.species[k]->atoms[active[j]];
                for(Index i=0;i<gases.species.size();++i) {
                    search.check();
                    amount-=std::exp(gas_scale+search.weights[i])*gases.species[i]->atoms[pivot];
                }
                for(const auto& phase:state->solids)amount-=phase.second*solids.species[phase.first]->atoms[pivot];
                if(!(amount>0) || !std::isfinite(mu))return {};
                potentials[std::find(active.begin(),active.end(),static_cast<int>(pivot))-active.begin()]=mu;
                state->solids.emplace_back(k,amount);
            }
            state->potentials=std::move(potentials);
            return state;
        }
        if(!pressure.advance(search.log_scale,error))return {};
    }
    return {};
}
} // namespace ethermo::detail
