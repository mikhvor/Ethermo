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
    double lo=0,hi=0;
    const double sign=value>0?-1.:1.;
    for(double width=1; ;width*=2) {
        if(!std::isfinite(width))return std::nullopt;
        u=sign*width;
        value=f(u);
        if(!std::isfinite(value))return std::nullopt;
        if(value<0)lo=u;else hi=u;
        if(sign*value>=0)break;
    }
    while(std::abs(value)>1e-12) {
        u=lo+(hi-lo)*.5;
        if(u==lo || u==hi)return std::nullopt;
        value=f(u);
        if(!std::isfinite(value))return std::nullopt;
        if(value<0)lo=u;else hi=u;
    }
    return u;
}

class Saturation {
    const Request& req;
    const Pair feed;
    const double log_scale;
    const std::vector<double>& g;
    std::vector<Pair> atoms,phases;
    const PhaseCandidates gases;
    const size_t first,second;
    struct Diluent {
        size_t position;
        double log_feed;
        std::vector<size_t> gases;
    };
    std::vector<Diluent> diluents;
    std::vector<double> log_moles;
    unsigned iterations{};
    const unsigned limit;
    BinarySaturation state;

    void check() const {
        if(req.budget)req.budget->checkpoint();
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
        // Atomic diluents have known total amounts, but can carry charge.
        // Normalize each group at every trial potential. Its contribution
        // to the derivative of total charge is a nonnegative variance.
        const auto balance=[&](double phi) {
            double pos=absent,neg=absent;
            for(size_t i=0;i<atoms.size();++i) {
                check();
                const double w=-gases.g_rt[i]+atoms[i].x*lambda.x+atoms[i].y*lambda.y+
                               gases.species[i]->charge*phi;
                if(!std::isfinite(w))throw TPNumericalError("Binary vapor potential outside range");
                log_moles[i]=w;
            }
            for(const auto& group:diluents) {
                double sum=absent;
                for(auto i:group.gases)sum=log_add(sum,log_moles[i]);
                const double potential=group.log_feed-log_scale-sum;
                state.potentials[group.position]=potential;
                for(auto i:group.gases)log_moles[i]+=potential;
            }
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
        const double target=det(feed,normal);
        double plus=target>0?std::log(target):absent;
        double minus=target<0?std::log(-target):absent;
        for(size_t i=0;i<atoms.size();++i) {
            check();
            const double d=det(atoms[i],normal);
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
               PhaseCandidates gas,PhaseCandidates solid,unsigned cap)
        : req(r),feed{r.element_moles[active[a]],r.element_moles[active[b]]},
          log_scale(std::log(*r.volume_m3)+std::log(standard_pressure)-std::log(gas_constant)-std::log(r.temperature_K)),
          g(solid.g_rt),gases(gas),first(a),second(b),log_moles(gas.species.size()),limit(cap) {
        state.potentials.resize(active.size());
        for(size_t j=0;j<active.size();++j)if(j!=a && j!=b)
            diluents.push_back({j,std::log(r.element_moles[active[j]]),{}});
        const auto pair=[&](const Species& s){return Pair{s.atoms[active[a]],s.atoms[active[b]]};};
        for(size_t i=0;i<gas.species.size();++i) {
            check();
            const auto& s=*gas.species[i];
            atoms.push_back(pair(s));
            for(auto& d:diluents)if(s.atoms[active[d.position]]!=0)d.gases.push_back(i);
        }
        for(const auto* s:solid.species)phases.push_back(pair(*s));
    }

    std::optional<BinarySaturation> solve() {
        // Of proportional rows, only those with the lowest free energy
        // per atom can be active. Keep ties for the strict stability test.
        std::vector<size_t> candidates;
        for(size_t i=0;i<phases.size();++i) {
            const auto a=phases[i];
            bool dominated=false;
            for(size_t j=0;j<phases.size();++j) {
                check();
                if(i==j)continue;
                const auto b=phases[j];
                if(det(a,b)!=0)continue;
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
            if(iterations>=limit)return std::nullopt;
            ++iterations;
            const Pair lambda{det({g[i],a.y},{g[j],b.y})/d,det({a.x,g[i]},{b.x,g[j]})/d};
            if(!stable(lambda,i,j))continue;
            vapor(lambda);
            if(add_phase(i,b) && add_phase(j,a))return state;
        }
        for(size_t i:candidates)if(one_phase(i))return state;
        return std::nullopt;
    }
};
} // namespace

std::optional<BinarySaturation> binary_saturation(const Request& req,const std::vector<int>& active,
                                                 PhaseCandidates gases,PhaseCandidates solids,
                                                 unsigned limit) {
    if(!req.volume_m3 || !req.fixed_species.empty() || active.size()<2 || solids.species.empty())
        return std::nullopt;
    // Only independent monatomic gases and their ions may be eliminated.
    // Every solid or molecule must be composed entirely of the chosen pair.
    std::vector<bool> coupled(active.size(),false);
    for(const auto* s:solids.species) {
        if(req.budget)req.budget->checkpoint();
        for(size_t j=0;j<active.size();++j)if(s->atoms[active[j]]!=0)coupled[j]=true;
    }
    for(const auto* s:gases.species) {
        if(req.budget)req.budget->checkpoint();
        size_t count=0;
        for(int e:active)if(s->atoms[e]!=0)++count;
        for(size_t j=0;j<active.size();++j) {
            const double n=s->atoms[active[j]];
            if(n!=0 && (count!=1 || n!=1))coupled[j]=true;
        }
    }
    std::vector<size_t> pair;
    for(size_t j=0;j<active.size();++j)if(coupled[j])pair.push_back(j);
    if(pair.size()>2)return std::nullopt;
    for(size_t j=0;pair.size()<2;++j)if(!coupled[j])pair.push_back(j);
    std::sort(pair.begin(),pair.end());
    return Saturation(req,active,pair[0],pair[1],gases,solids,limit).solve();
}
} // namespace ethermo::detail
