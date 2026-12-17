#include "condensed_tv.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace ethermo::detail {
namespace {
struct Pair {
    double x,y;
};
double dot(Pair a,Pair b) {return a.x*b.x+a.y*b.y;}

// Compute a.x*b.y - a.y*b.x, retaining the rounding error of the
// second product. Used before summation so a bulk phase cancels exactly.
double det(Pair a,Pair b) {
    const double q=a.y*b.x;
    return std::fma(a.x,b.y,-q)-std::fma(a.y,b.x,-q);
}

constexpr double absent=-std::numeric_limits<double>::infinity();
double log_add(double a,double b) {
    if(a==absent)return b;
    return std::max(a,b)+std::log1p(std::exp(-std::abs(a-b)));
}

// The sign of f follows an increasing balance. On success the last
// evaluation is at the returned root, including its vapor composition.
template<class Evaluate>
std::optional<double> balance_root(Evaluate f) {
    double u=0, value=f(0);
    if(!std::isfinite(value))return std::nullopt;
    if(std::abs(value)<=1e-12)return u;
    double lo=0,hi=0,flo=value,fhi=value;
    const auto update=[&]() {
        if(value<0) {lo=u;flo=value;}
        else {hi=u;fhi=value;}
    };
    const double sign=value>0?-1.:1.;
    for(double width=1; ;width*=2) {
        if(!std::isfinite(width))return std::nullopt;
        u=sign*width;
        value=f(u);
        if(!std::isfinite(value))return std::nullopt;
        update();
        if(sign*value>=0)break;
    }
    // Pressure matching repeatedly solves this balance at nearby volumes.
    // Interpolate on the bracket, bisect after a stalled interpolation.
    bool bisect=false;
    while(std::abs(value)>1e-12) {
        const double best=std::min(-flo,fhi);
        const double trial=lo+(hi-lo)*(-flo/(fhi-flo));
        const bool interpolate=!bisect && trial>lo && trial<hi;
        u=interpolate?trial:lo+(hi-lo)*.5;
        if(u==lo || u==hi)return std::nullopt;
        value=f(u);
        if(!std::isfinite(value))return std::nullopt;
        bisect=interpolate && std::abs(value)>.5*best;
        update();
    }
    return u;
}

class Saturation {
    const Request& req;
    const Pair feed;
    double log_scale{};
    double log_fixed=absent,positive=absent,negative=absent;
    Pair original{},fixed_atoms{};
    int fixed_charge{};
    const std::vector<double>& g;
    std::vector<Pair> atoms,phases;
    const PhaseCandidates gases;
    const size_t first,second;
    // Each element outside the coupled pair has a separate inventory.
    // Its gas may contain dimers, higher clusters and ions. The derivative
    // of log(gas atoms) with respect to its potential is a weighted mean
    // of positive atom counts. A pure condensate caps that potential.
    struct Carrier {size_t gas;double atoms,log_atoms;};
    struct Reservoir {
        size_t position;
        double log_feed;
        std::vector<Carrier> gases;
        std::vector<std::pair<size_t,double>> solids;
        double cap=std::numeric_limits<double>::infinity();
        size_t phase{};
        double log_fraction{};
    };
    std::vector<Reservoir> reservoirs;
    std::vector<double> log_moles;
    unsigned iterations{};
    const unsigned limit;
    SaturationCandidate state;
    const bool separate_only;
    std::optional<size_t> preferred;

    void check() const {
        if(req.budget)req.budget->checkpoint();
    }

    void normalize(Reservoir& group) {
        const double target=group.log_feed-log_scale;
        // A single carrier at the full inventory provides an upper
        // bound. Newton steps from above stay above the unbounded root.
        double potential=group.cap;
        for(const auto& gas:group.gases) {
            check();
            potential=std::min(potential,(target-gas.log_atoms-log_moles[gas.gas])/gas.atoms);
        }
        if(!std::isfinite(potential))throw TPNumericalError("Missing gas and condensate for element");
        for(unsigned pass=0;;++pass) {
            check();
            double sum=absent;
            for(const auto& gas:group.gases)
                sum=log_add(sum,log_moles[gas.gas]+gas.log_atoms+gas.atoms*potential);
            group.log_fraction=sum-target;
            if(group.log_fraction<=1e-13)break;
            if(pass>=32 || !std::isfinite(sum))throw TPNumericalError("Unresolved vapor inventory");
            double slope=0;
            for(const auto& gas:group.gases)
                slope+=gas.atoms*std::exp(log_moles[gas.gas]+gas.log_atoms+gas.atoms*potential-sum);
            const double next=potential-group.log_fraction/slope;
            if(next==potential)break;
            potential=next;
        }
        state.potentials[group.position]=potential;
        for(const auto& gas:group.gases)log_moles[gas.gas]+=gas.atoms*potential;
    }

    // Only the final charge-balanced state determines which reservoirs
    // contain condensate. Tied competing phases cannot be assigned uniquely.
    bool add_reservoirs() {
        for(const auto& group:reservoirs) {
            check();
            const double potential=state.potentials[group.position];
            const bool saturated=potential==group.cap;
            for(const auto& [id,count]:group.solids) {
                if(saturated && id==group.phase) {
                    if(!(group.log_fraction < -1e-12))return false;
                    const double amount=std::exp(group.log_feed)*(-std::expm1(group.log_fraction))/count;
                    if(!std::isfinite(amount) || amount<std::numeric_limits<double>::min())return false;
                    state.solids.emplace_back(id,amount);
                } else if(!(g[id]-count*potential>1e-10))return false;
            }
        }
        return true;
    }

    // At fixed pressure the amount of gas is unique only if its elemental
    // composition is independent of the present condensates. Equivalently,
    // the feed must lie outside their span. A wholly gaseous element is
    // sufficient. Otherwise project the pair onto the remaining direction.
    bool gas_amount_determined() const {
        if(log_fixed!=absent)return true;
        for(const auto& group:reservoirs)
            if(state.potentials[group.position]<group.cap)return true;
        if(separate_only || state.solids.size()>=state.potentials.size())return false;
        for(const auto& entry:state.solids) {
            const auto v=phases[entry.first];
            if(v.x==0 && v.y==0)continue;
            const double excess=det(feed,v);
            // With just two elements and a single solid, the compensated
            // projection is the entire excess left for the vapor. There
            // is no subtracted fixed inventory or other phase to cancel.
            // Still require a resolved pressure crossing and verify the
            // projected balance on the returned amounts in solve_equilibrium.
            if(state.potentials.size()==2 && req.fixed_species.empty() && v.x>0 && v.y>0)
                return std::isnormal(excess);
            return std::abs(excess)>1e-12*std::hypot(feed.x,feed.y)*std::hypot(v.x,v.y);
        }
        return false;
    }

    // At fixed V and T the potentials give absolute amounts, even when
    // the whole vapor is much smaller than one ulp of the solid amount.
    void vapor(Pair lambda) {
        check();
        if(iterations>=limit)throw TPNumericalError("Binary saturation iteration limit reached");
        ++iterations;
        state.potentials[first]=lambda.x;
        state.potentials[second]=lambda.y;
        state.iterations=iterations;
        state.solids.clear();
        // Normalize the independent inventories at every charge trial.
        const auto balance=[&](double phi) {
            double pos=positive,neg=negative;
            for(size_t i=0;i<atoms.size();++i) {
                check();
                const double w=-gases.g_rt[i]+atoms[i].x*lambda.x+atoms[i].y*lambda.y+
                               gases.species[i]->charge*phi;
                if(!std::isfinite(w))throw TPNumericalError("Binary vapor potential outside range");
                log_moles[i]=w;
            }
            for(auto& group:reservoirs)normalize(group);
            state.log_gas_moles=absent;
            for(size_t i=0;i<atoms.size();++i) {
                check();
                log_moles[i]+=log_scale;
                state.log_gas_moles=log_add(state.log_gas_moles,log_moles[i]);
                const double z=gases.species[i]->charge;
                if(!z)continue;
                auto& total=z>0?pos:neg;
                total=log_add(total,log_moles[i]+std::log(std::abs(z)));
            }
            return req.ionized?pos-neg:0.;
        };
        const auto phi=balance_root(balance);
        if(!phi)throw TPNumericalError("Binary vapor charge unresolved");
        state.charge_potential=*phi;
    }

    bool stable(Pair lambda,size_t phase_a,size_t phase_b) const {
        for(size_t i=0;i<phases.size();++i) {
            check();
            const auto v=phases[i];
            if(v.x==0 && v.y==0)continue;
            const double affinity=g[i]-dot(v,lambda);
            const double scale=1+std::abs(g[i])+std::abs(v.x*lambda.x)+std::abs(v.y*lambda.y);
            const double margin=std::max(1e-10,64*std::numeric_limits<double>::epsilon()*scale);
            if(!std::isfinite(affinity) || !std::isfinite(margin))return false;
            if(i==phase_a || i==phase_b) {
                if(std::abs(affinity)>1e-10)return false;
            } else if(affinity<=margin)return false;
        }
        return true;
    }

    // Project the inventory perpendicular to an already saturated phase.
    // These are sums of positive terms, evaluated in log space. Their
    // difference determines the amount left for the other condensate.
    std::pair<double,double> projection(Pair normal) const {
        // For a single fixed ion subtract a multiple of the charge balance
        // so its coefficient is exactly zero. For NaCl(s) with fixed Cl-
        // this gives Na - Cl - z, cancelling both Cl- and the dominant Na+
        // before summing the trace vapors, even at equal feed amounts.
        const double shift=fixed_charge ? det(fixed_atoms,normal)/fixed_charge : 0.;
        const double target=det(fixed_charge ? original : feed,normal);
        double plus=target>0?std::log(target):absent;
        double minus=target<0?std::log(-target):absent;
        for(size_t i=0;i<atoms.size();++i) {
            check();
            const double d=det(atoms[i],normal)-shift*gases.species[i]->charge;
            if(d==0)continue;
            auto& sum=d>0?minus:plus;
            sum=log_add(sum,log_moles[i]+std::log(std::abs(d)));
        }
        return {plus,minus};
    }

    bool add_phase(size_t i,Pair normal) {
        const double divisor=det(phases[i],normal);
        if(divisor==0 || !std::isfinite(divisor))return false;
        auto [p,n]=projection(normal);
        if(divisor<0)std::swap(p,n);
        if(!(p>n) || p-n<=1e-12)return false;
        const double amount=std::exp(p-std::log(std::abs(divisor)))*(-std::expm1(n-p));
        if(!std::isfinite(amount) || amount<std::numeric_limits<double>::min())return false;
        state.solids.emplace_back(i,amount);
        return true;
    }

    // A single phase fixes one linear combination of potentials. Along
    // the remaining direction the projected vapor balance is monotone:
    // its derivative is a sum of squares after eliminating charge.
    bool one_phase(size_t i) {
        const auto a=phases[i];
        const double length=std::hypot(a.x,a.y);
        const Pair dir{a.y/length,-a.x/length};
        const Pair base{a.x/length*(g[i]/length),a.y/length*(g[i]/length)};
        const auto at=[&](double u){return Pair{base.x+dir.x*u,base.y+dir.y*u};};
        const auto residual=[&](double u){
            vapor(at(u));
            const auto [p,n]=projection(a);
            return n-p;
        };
        const auto u=balance_root(residual);
        return u && stable(at(*u),i,i) && add_phase(i,a.x>=a.y?Pair{0,1}:Pair{1,0});
    }
public:
    Saturation(const Request& r,const std::vector<int>& active,size_t a,size_t b,
               PhaseCandidates gas,PhaseCandidates solid,unsigned cap,const FixedVapor* fixed)
        : req(r),feed{r.element_moles[active[a]],r.element_moles[active[b]]},
          g(solid.g_rt),gases(gas),first(a),second(b),log_moles(gas.species.size()),limit(cap),
          separate_only(a==b) {
        state.potentials.resize(active.size());
        for(size_t j=0;j<active.size();++j)if(separate_only || (j!=a && j!=b))
            reservoirs.push_back({j,std::log(r.element_moles[active[j]]),{},{}});
        const auto pair=[&](const Species& s){return separate_only?Pair{}:Pair{s.atoms[active[a]],s.atoms[active[b]]};};
        if(fixed) {
            if(fixed->moles>0)log_fixed=std::log(fixed->moles);
            if(fixed->net_charge>0)positive=std::log(fixed->net_charge);
            if(fixed->net_charge<0)negative=std::log(-fixed->net_charge);
            if(!separate_only && fixed->species.size()==1 && fixed->net_charge!=0) {
                const auto& ion=*fixed->species.front().first;
                if(ion.charge==1 || ion.charge==-1) {
                    fixed_charge=ion.charge;
                    fixed_atoms=pair(ion);
                    original={fixed->original[active[a]],fixed->original[active[b]]};
                }
            }
        }
        for(size_t i=0;i<gas.species.size();++i) {
            check();
            const auto& s=*gas.species[i];
            atoms.push_back(pair(s));
            for(auto& d:reservoirs) {
                const double n=s.atoms[active[d.position]];
                if(n>0)d.gases.push_back({i,n,std::log(n)});
            }
        }
        for(size_t i=0;i<solid.species.size();++i) {
            check();
            const auto& s=*solid.species[i];
            phases.push_back(pair(s));
            for(auto& d:reservoirs) {
                const double n=s.atoms[active[d.position]];
                if(n<=0)continue;
                d.solids.emplace_back(i,n);
                if(g[i]/n<d.cap) {d.cap=g[i]/n;d.phase=i;}
            }
        }
    }

    bool at_scale(double scale) {
        log_scale=scale;
        if(separate_only) {
            vapor({});
            return add_reservoirs() && !state.solids.empty();
        }
        if(preferred && one_phase(*preferred))return add_reservoirs();
        // Of proportional rows, only those with the lowest free energy
        // per atom can be active. Keep ties for the strict stability test.
        std::vector<size_t> candidates;
        for(size_t i=0;i<phases.size();++i) {
            const auto a=phases[i];
            if(a.x==0 && a.y==0)continue;
            bool dominated=false;
            for(size_t j=0;j<phases.size();++j) {
                check();
                if(i==j)continue;
                const auto b=phases[j];
                if((b.x==0 && b.y==0) || det(a,b)!=0)continue;
                const bool use_x=a.x>=a.y;
                if(g[i]*(use_x?b.x:b.y)>g[j]*(use_x?a.x:a.y)) {
                    dominated=true;
                    break;
                }
            }
            if(!dominated)candidates.push_back(i);
        }
        // With two independent active phases both potentials are fixed.
        // Every other phase must be strictly unfavorable at that point.
        for(size_t i:candidates)for(size_t j:candidates) {
            if(j>=i)break;
            check();
            const auto a=phases[i],b=phases[j];
            const double d=det(a,b);
            if(std::abs(d)<=1e-12*std::hypot(a.x,a.y)*std::hypot(b.x,b.y))continue;
            if(iterations>=limit)return false;
            ++iterations;
            const Pair lambda{det({g[i],a.y},{g[j],b.y})/d,det({a.x,g[i]},{b.x,g[j]})/d};
            if(!stable(lambda,i,j))continue;
            vapor(lambda);
            if(add_phase(i,b) && add_phase(j,a))return add_reservoirs();
        }
        for(size_t i:candidates)if(i!=preferred && one_phase(i)) {
            preferred=i;
            return add_reservoirs();
        }
        return false;
    }

    std::optional<SaturationCandidate> solve() {
        if(req.volume_m3) {
            const double scale=std::log(*req.volume_m3)+std::log(standard_pressure)
                              -std::log(gas_constant)-std::log(req.temperature_K);
            if(at_scale(scale))return state;
            return std::nullopt;
        }
        // At fixed pressure the same equations apply with scale = n_g P0/P.
        // Match the pressure by changing this one factor. The equilibrium
        // pressure is nonincreasing with volume at fixed temperature.
        double inventory=0;
        for(double n:req.element_moles)inventory+=n;
        const double target=std::log(req.pressure_Pa)-std::log(standard_pressure);
        // Pressure includes the fixed gas. The returned log_gas_moles
        // must still describe only the free species for the KKT check.
        const auto pressure_error=[&]{return log_add(log_fixed,state.log_gas_moles)-log_scale-target;};
        double scale=log_add(log_fixed,std::log(inventory))-target;
        double previous=0,last_error=0,lo=absent,hi=-absent;
        bool have_previous=false;
        for(unsigned step=0;step<48;++step) {
            check();
            if(!at_scale(scale)) {
                // A large trial volume may have evaporated the pair.
                // No sign can be assigned to an unsolved trial.
                if(have_previous)return std::nullopt;
                scale-=2;
                continue;
            }
            const double error=pressure_error();
            if(!std::isfinite(error))return std::nullopt;
            if(std::abs(error)<1e-11) {
                if(!gas_amount_determined())return std::nullopt;
                // A trace inert gas can put the requested pressure just
                // below the saturation plateau, within the residual tolerance.
                // Require a resolved sign change on both sides of the root.
                auto result=state;
                constexpr double delta=1e-7,margin=4e-12;
                if(!at_scale(scale-delta) || !(pressure_error()>margin) ||
                   !at_scale(scale+delta) || !(pressure_error()< -margin))
                    return std::nullopt;
                result.iterations=iterations;
                return result;
            }
            if(error>0)lo=scale;else hi=scale;
            // Near saturation the vapor pressure barely changes until
            // the gas volume becomes comparable to the small excess feed.
            // If the secant is flat, keep seeking the lower bracket on
            // the log scale instead of repeating a tiny pressure step.
            double next=scale+error;
            if(have_previous && error<0 && lo==absent)next=std::min(next,scale-2.);
            if(have_previous && error!=last_error) {
                const double trial=scale-error*(scale-previous)/(error-last_error);
                if(std::isfinite(trial) && (trial-scale)*error>0 && std::abs(trial-scale)<8)next=trial;
            }
            // After a sign change, a trial can land on the same flat
            // branch again. Bisect if interpolation stalls there.
            const bool stalled=have_previous && std::isfinite(lo) && std::isfinite(hi) &&
                std::signbit(error)==std::signbit(last_error) && std::abs(error)>.5*std::abs(last_error);
            if(stalled || !(next>lo && next<hi)) {
                if(!std::isfinite(lo) || !std::isfinite(hi))return std::nullopt;
                next=lo+(hi-lo)*.5;
            }
            have_previous=true;previous=scale;last_error=error;scale=next;
        }
        return std::nullopt;
    }
};
} // namespace

std::optional<SaturationCandidate> binary_saturation(const Request& req,const std::vector<int>& active,
                                                 PhaseCandidates gases,PhaseCandidates solids,
                                                 unsigned limit,const FixedVapor* fixed) {
    if((!req.fixed_species.empty() && !fixed) || active.size()<2 || solids.species.empty())return std::nullopt;
    // Keep every mixed molecule and mixed solid in the same pair. A
    // one-element phase can be eliminated, regardless of stoichiometry.
    std::vector<size_t> pair;
    for(const auto* list:{&solids.species,&gases.species})for(const auto* s:*list) {
        if(req.budget)req.budget->checkpoint();
        size_t first=active.size();
        for(size_t j=0;j<active.size();++j) {
            if(s->atoms[active[j]]==0)continue;
            if(first==active.size()) {first=j;continue;}
            if(pair.empty())pair={first,j};
            if(pair[0]!=first || pair[1]!=j)return std::nullopt;
        }
    }
    const size_t a=pair.empty()?0:pair[0],b=pair.empty()?0:pair[1];
    return Saturation(req,active,a,b,gases,solids,limit,fixed).solve();
}
} // namespace ethermo::detail
