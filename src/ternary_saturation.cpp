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

struct Search {
    const Request& req;
    PhaseCandidates gases,solids;
    unsigned limit;
    Triple feed{};
    std::vector<Triple> gas_atoms,solid_atoms;
    std::vector<double> weights;
    unsigned iterations{};
    double log_scale{},log_max_gas{};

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
            const auto charge=gases.species[s]->charge;
            if(charge>0)plus=log_sum(plus,w);
            if(charge<0)minus=log_sum(minus,w);
        }
        if(req.ionized)out.charge=(minus-plus)*.5;
        out.log_z=-infinity;
        for(Index s=0;s<gas_atoms.size();++s) {
            if((s&31)==0)check();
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

    // At fixed V, near the composition of a single compound, solve two
    // log balances on its saturation plane. Even a one-ULP difference
    // in the feed can be large relative to the remaining vapor.
    std::optional<SaturationCandidate> congruent(Index k) {
        const auto& a=solid_atoms[k];
        if(!(a[0]>0 && a[1]>0 && a[2]>0))return {};
        const double total=feed[0]/a[0];
        for(Index e=1;e<3;++e) {
            const double n=feed[e]/a[e];
            if(std::nextafter(std::nextafter(n,total),total)!=total)return {};
        }
        if(iterations>=limit)return {};
        double x=solids.g_rt[k]/(a[0]+a[1]+a[2]),y=x;
        Triple axis{0,0,1};
        auto d1=projection(a,axis);
        const auto other=projection(a,Triple{0,-1,0});
        // Eliminate the most abundant independent gas from the second
        // equation. Otherwise both balances can lose the same trace.
        vapor({x,x,x},d1);
        Index anchor=none;
        for(Index s=0;s<gas_atoms.size();++s) {
            check();
            if((d1[s]!=0 || other[s]!=0) && (anchor==none || weights[s]>weights[anchor]))anchor=s;
        }
        if(anchor==none)return {};
        if(d1[anchor]==0) {axis={0,-1,0};d1=other;}
        const auto d2=projection(a,gas_atoms[anchor]);
        const double target1=exact_centered_determinant(feed,a,axis);
        const double target2=exact_centered_determinant(feed,a,gas_atoms[anchor]);
        const auto balance=[&](const Vapor& gas,double target) {
            double plus=gas.positive,minus=gas.negative;
            if(target>0)minus=log_sum(minus,std::log(target)-log_scale);
            if(target<0)plus=log_sum(plus,std::log(-target)-log_scale);
            return plus-minus;
        };
        const auto point=[&](double x,double y) {
            return Triple{(solids.g_rt[k]-a[1]*x-a[2]*y)/a[0],x,y};
        };
        const auto equations=[&](double x,double y) {
            const auto lambda=point(x,y);
            const auto p=vapor(lambda,d1),q=vapor(lambda,d2);
            return std::array<double,2>{balance(p,target1),balance(q,target2)};
        };
        const double h=std::cbrt(std::numeric_limits<double>::epsilon());
        while(limit-iterations>=2) {
            const auto f=equations(x,y);
            if(!std::isfinite(f[0]) || !std::isfinite(f[1]))return {};
            const double norm=std::max(std::abs(f[0]),std::abs(f[1]));
            if(norm<1e-11) {
                if(iterations==limit)return {};
                const auto lambda=point(x,y);
                for(Index j=0;j<solid_atoms.size();++j) {
                    check();
                    if(j!=k && !(solids.g_rt[j]-dot(lambda,solid_atoms[j])>1e-10))return {};
                }
                const auto gas=vapor(lambda,d1);
                const double log_n=gas.log_z+log_scale;
                const double solid=total-std::exp(log_n)*gas.mean[0]/a[0];
                if(!(solid>0))return {};
                return SaturationCandidate{{lambda.begin(),lambda.end()},log_n,gas.charge,{{k,solid}},iterations};
            }
            if(limit-iterations<4)return {};
            const double dx=h*(1+std::abs(x)),dy=h*(1+std::abs(y));
            const auto fx=equations(x+dx,y),fy=equations(x,y+dy);
            const double ax=(fx[0]-f[0])/dx,ay=(fy[0]-f[0])/dy;
            const double bx=(fx[1]-f[1])/dx,by=(fy[1]-f[1])/dy;
            const double det=ax*by-ay*bx;
            if(det==0 || !std::isfinite(det))return {};
            const double sx=(ay*f[1]-by*f[0])/det,sy=(bx*f[0]-ax*f[1])/det;
            bool accepted=false;
            for(double scale=1;limit-iterations>=2;scale*=.5) {
                const double tx=x+scale*sx,ty=y+scale*sy;
                if((tx==x && ty==y) || !std::isfinite(tx) || !std::isfinite(ty))break;
                const auto r=equations(tx,ty);
                if(std::max(std::abs(r[0]),std::abs(r[1]))<norm) {
                    x=tx;y=ty;accepted=true;break;
                }
            }
            if(!accepted)return {};
        }
        return {};
    }

    // Two independent active solids impose two equations on the three
    // potentials. On their line the remaining solid inequalities are
    // just lower/upper bounds. A third solid can occur only at an endpoint.
    std::optional<SaturationCandidate> pair(Index a,Index b) {
        const auto& u=solid_atoms[a];
        const auto& v=solid_atoms[b];
        auto d=cross(u,v);
        const double norm2=dot(d,d);
        if(!(norm2>0))return {};
        const auto first=cross(v,d),second=cross(d,u);
        Triple origin{};
        for(Index e=0;e<3;++e)
            origin[e]=(solids.g_rt[a]*first[e]+solids.g_rt[b]*second[e])/norm2;
        double target=exact_centered_determinant(feed,u,v);
        const bool reversed=target<0;
        if(reversed) {
            for(auto& x:d)x=-x;
            target=-target;
        }
        if(!req.volume_m3 && !(target>0))return {};
        double lo=-infinity,hi=infinity;
        Index lower=none,upper=none;
        for(Index k=0;k<solid_atoms.size();++k) {
            if((k&31)==0)check();
            if(k==a || k==b)continue;
            const double slope=exact_centered_determinant(solid_atoms[k],u,v)*(reversed?-1.:1.);
            const double rhs=solids.g_rt[k]-dot(origin,solid_atoms[k]);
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
                if(k==a || k==b || k==c)continue;
                if(!(solids.g_rt[k]-dot(lambda,solid_atoms[k])>1e-10))return {};
            }
            const auto gas=vapor(lambda,coefficients);
            double log_n=log_scale+gas.log_z;
            if(!req.volume_m3) {
                if(std::abs(gas.log_z-log_scale)>1e-10 || !(gas.positive>gas.negative))return {};
                const double excess=gas.positive+std::log(-std::expm1(gas.negative-gas.positive));
                log_n=std::log(target)+gas.log_z-excess;
            }
            const double n=std::exp(log_n);
            if(!(n>0) || !std::isfinite(n))return {};
            Triple remainder{};
            for(Index e=0;e<3;++e)remainder[e]=feed[e]-n*gas.mean[e];
            SaturationCandidate result;
            if(c!=none) {
                // Project the vapor before subtracting it from the feed.
                // A trace can be below one ULP of each bulk quantity.
                const double z=projected_remainder(target,gas.positive,gas.negative,log_scale)
                              /(exact_centered_determinant(solid_atoms[c],u,v)*(reversed?-1.:1.));
                if(!(z>0))return {};
                result.solids.emplace_back(c,z);
                for(Index e=0;e<3;++e)remainder[e]-=z*solid_atoms[c][e];
            }
            const auto quantity=[&](const Triple& phase,const Triple& other) {
                const auto& third=c==none ? d : solid_atoms[c];
                const auto projected=projection(other,third);
                double plus=-infinity,minus=-infinity;
                for(Index j=0;j<weights.size();++j) {
                    if((j&31)==0)check();
                    const double p=projected[j];
                    if(p>0)plus=log_sum(plus,weights[j]+std::log(p));
                    if(p<0)minus=log_sum(minus,weights[j]+std::log(-p));
                }
                const double total=exact_centered_determinant(feed,other,third);
                return projected_remainder(total,plus,minus,log_n-gas.log_z)/exact_centered_determinant(phase,other,third);
            };
            const double x=quantity(u,v),y=quantity(v,u);
            if(!(x>0 && y>0))return {};
            for(Index e=0;e<3;++e)
                if(!(std::abs(remainder[e]-x*u[e]-y*v[e])<=1e-11*feed[e]))return {};
            result.solids.emplace_back(a,x);
            result.solids.emplace_back(b,y);
            result.potentials.assign(lambda.begin(),lambda.end());
            result.log_gas_moles=log_n;
            result.charge_potential=gas.charge;
            result.iterations=iterations;
            return result;
        };
        if(req.volume_m3) {
            if(lower!=none)if(auto result=candidate(lo,lower))return result;
            if(upper!=none)if(auto result=candidate(hi,upper))return result;
        }
        // At fixed V the projected vapor balance is monotone. At fixed
        // P log Z is convex: only its increasing branch can have the
        // positive projected inventory chosen above.
        const auto compare=[&](double t) {
            const auto gas=vapor(point(t),coefficients);
            if(!req.volume_m3) {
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
                if(right==hi)return {};
                right=std::min(hi,left+delta);
            } else {
                if(left==lo)return {};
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

std::optional<SaturationCandidate> ternary_saturation(const Request& req,const std::vector<int>& active,
        PhaseCandidates gases,PhaseCandidates solids,unsigned limit) {
    if(active.size()!=3 || solids.species.empty() || !req.fixed_species.empty())return {};
    Search search{req,gases,solids,limit,{},{},{},{}};
    search.log_scale=req.volume_m3 ?
        std::log(*req.volume_m3)+std::log(standard_pressure)-std::log(gas_constant)-std::log(req.temperature_K) :
        std::log(req.pressure_Pa)-std::log(standard_pressure);
    const auto select=[&](const ElementVector& atoms) {
        return Triple{atoms[active[0]],atoms[active[1]],atoms[active[2]]};
    };
    search.feed=select(req.element_moles);
    for(const auto* phase:solids.species) {
        search.check();
        search.solid_atoms.push_back(select(phase->atoms));
    }
    double fewest=infinity;
    for(const auto* gas:gases.species) {
        search.check();
        if(gas->charge>1 || gas->charge< -1)return {};
        const auto atoms=select(gas->atoms);
        const double count=atoms[0]+atoms[1]+atoms[2];
        if(count>0)fewest=std::min(fewest,count);
        search.gas_atoms.push_back(atoms);
    }
    // The total gas cannot exceed the number of atoms divided by the
    // smallest molecular atom count, plus at most one electron per ion.
    if(!std::isfinite(fewest))return {};
    search.log_max_gas=std::log(search.feed[0]+search.feed[1]+search.feed[2])-std::log(fewest)+std::log(2.);
    unsigned pairs=0;
    search.weights.resize(gases.species.size());
    if(req.volume_m3)for(Index k=0;k<solids.species.size();++k) {
        search.check();
        if(auto result=search.congruent(k))return result;
    }
    for(Index a=0;a<solids.species.size();++a)for(Index b=0;b<a;++b) {
        search.check();
        if(search.iterations>=limit || pairs++>=limit)return {};
        if(auto result=search.pair(a,b))return result;
    }
    return {};
}
} // namespace ethermo::detail
