#include "phase_balances.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace ethermo::detail {
namespace {
using Vector=std::vector<double>;
using Index=std::size_t;

// The input is already rounded to a one-kilogram basis. Keep even a
// one-ulp excess of an element when multiple large products cancel.
double projected_feed(const Vector& direction,const Vector& feed) {
    Vector expansion;
    const auto add=[&](double value) {
        Index n=0;
        for(double term:expansion) {
            const double sum=value+term;
            const double v=sum-value;
            const double error=(value-(sum-v))+(term-v);
            if(!std::isfinite(sum) || (error && !std::isnormal(error)))
                throw TPNumericalError("Unrepresentable phase balance");
            if(error)expansion[n++]=error;
            value=sum;
        }
        expansion.resize(n);
        if(value)expansion.push_back(value);
    };
    for(Index j=0;j<feed.size();++j)if(direction[j]!=0) {
        const double product=direction[j]*feed[j];
        if(!std::isfinite(product) || std::abs(product)<std::numeric_limits<double>::min()/std::numeric_limits<double>::epsilon())
            throw TPNumericalError("Unrepresentable phase balance product");
        add(std::fma(direction[j],feed[j],-product));
        add(product);
    }
    return std::accumulate(expansion.begin(),expansion.end(),0.);
}

// Restrict this retry to integral stoichiometries. Reject any intermediate
// that could round an exact zero into a nonzero trace coefficient.
double checked_integer(double value) {
    if(!(std::abs(value)<0x1p52) || std::trunc(value)!=value)
        throw TPNumericalError("Phase projection needs small integer coefficients");
    return value;
}
double dot(const Vector& direction,const Species& species,const std::vector<int>& active) {
    double sum=0;
    for(Index j=0;j<active.size();++j) {
        const double count=species.atoms[active[j]];
        if(count!=0)sum=checked_integer(sum+checked_integer(direction[j]*checked_integer(count)));
    }
    return sum;
}
void eliminate(Vector& dst,const Vector& src,double a,double b) {
    long long divisor=0;
    for(Index i=0;i<dst.size();++i) {
        dst[i]=checked_integer(checked_integer(a*dst[i])-checked_integer(b*src[i]));
        divisor=std::gcd(divisor,static_cast<long long>(dst[i]));
    }
    if(!divisor)throw TPNumericalError("Dependent phase balance");
    for(double& x:dst)x/=static_cast<double>(divisor);
}
} // namespace

double fixed_feed_target(const Vector& direction,const Request& original,const std::vector<int>& active,
                         const std::vector<std::pair<const Species*,double>>& fixed,double charge_factor) {
    if(direction.size()!=active.size())throw TPNumericalError("Missing phase balance direction");
    Vector coefficients=direction,amounts;
    for(Index j=0;j<active.size();++j) {
        checked_integer(coefficients[j]);
        amounts.push_back(original.element_moles[active[j]]);
    }
    for(const auto& item:fixed) {
        if(original.budget)original.budget->checkpoint();
        if(!item.second)continue;
        coefficients.push_back(checked_integer(-dot(direction,*item.first,active)-
                                               checked_integer(charge_factor*item.first->charge)));
        amounts.push_back(item.second);
    }
    return projected_feed(coefficients,amounts);
}

bool redundant_charge(const Request& original,const std::vector<int>& active,std::size_t rank,
                      const std::vector<const Species*>& gases,const std::vector<const Species*>& solids,
                      const std::vector<std::pair<const Species*,double>>& fixed,double fixed_charge) {
    const auto m=active.size();
    std::vector<Vector> rows(m,Vector(m+1));
    for(Index j=0;j<m;++j)rows[j][j]=1;
    Vector relation(m+1);
    relation.back()=1;
    for(const auto* group:{&gases,&solids})for(const auto* s:*group) {
        if(original.budget)original.budget->checkpoint();
        const double q=checked_integer(dot(relation,*s,active)+checked_integer(relation.back()*s->charge));
        Index pivot=rows.size();
        Vector values;
        for(Index i=0;i<rows.size();++i) {
            const double v=dot(rows[i],*s,active);
            values.push_back(v);
            if(v && (pivot==rows.size() || std::abs(v)<std::abs(values[pivot])))pivot=i;
        }
        if(pivot==rows.size()) {
            if(q)return false;
            continue;
        }
        if(q)eliminate(relation,rows[pivot],values[pivot],q);
        for(Index i=0;i<rows.size();++i)if(i!=pivot && values[i])
            eliminate(rows[i],rows[pivot],values[pivot],values[i]);
        rows.erase(rows.begin()+pivot);
    }
    const double factor=relation.back();
    relation.pop_back();
    if(!factor || m-rows.size()!=rank)return false;
    // Every remaining row is a separate dependency among the elements.
    // A compatible charge equation alone cannot certify these balances.
    for(auto& row:rows) {
        row.pop_back();
        if(fixed_feed_target(row,original,active,fixed)!=0)return false;
    }
    // relation.atoms + factor * charge = 0 for every free species.
    // Test the same identity against the original feed minus all FIX.
    if(fixed_feed_target(relation,original,active,fixed,factor)==0)return true;

    // One element supplied entirely in a fixed charge ratio can be off
    // by two ULPs after mass normalization, just as for an explicit FIX
    // of its ion. Never round a difference between two charged groups.
    if(!rows.empty() || std::count_if(relation.begin(),relation.end(),[](double c){return c!=0;})!=1)return false;
    const auto j=std::find_if(relation.begin(),relation.end(),[](double c){return c!=0;})-relation.begin();
    const auto e=active[j];
    for(const auto& item:fixed)if(item.second && item.first->atoms[e])return false;
    const double b=original.element_moles[e],expected=factor*fixed_charge/relation[j];
    return expected>0 && std::isfinite(expected) && std::nextafter(std::nextafter(b,expected),expected)==expected;
}

bool reconcile_fixed_feed(PairedPhase& row,const Request& original,const std::vector<int>& active,
                          const std::vector<std::pair<const Species*,double>>& fixed) {
    if(row.direction.size()!=active.size())return false;
    const double excess=fixed_feed_target(row.direction,original,active,fixed);
    if(std::abs(row.target-excess)>1e-10*std::abs(excess))return false;
    row.target=excess;
    return true;
}

PhaseBalances phase_balances(const Request& req,const std::vector<int>& active,
                             PhaseCandidates gases,PhaseCandidates solids,
                             const std::vector<Index>& phases,const Vector& weights,PhaseBalanceMode mode,
                             const FixedPhaseFeed* pinned_feed) {
    const bool include_charge=mode==PhaseBalanceMode::verify && req.ionized;
    const auto m=active.size()+(include_charge?1:0);
    std::vector<Vector> rows(m,Vector(m));
    Vector feed;
    for(Index i=0;i<m;++i) {
        rows[i][i]=1;
        // A final charge coordinate has a zero target for a neutral feed.
        // projected_feed sums only the material coordinates in feed.
        if(i<active.size())feed.push_back(req.element_moles[active[i]]);
    }
    const auto coefficient=[&](const Vector& row,const Species& species) {
        const double material=dot(row,species,active);
        return include_charge ? checked_integer(material+checked_integer(row.back()*species.charge)) : material;
    };
    std::vector<bool> used(m),pinned(m);
    // Eliminate the active phases first. Then cancel the largest gas
    // contributions in all other rows before differentiating log sums.
    const auto pivot=[&](const Species& species,bool solid) {
        if(req.budget)req.budget->checkpoint();
        Index p=m;
        Vector coefficients;
        for(Index i=0;i<m;++i) {
            const double d=coefficient(rows[i],species);
            coefficients.push_back(d);
            if(!used[i] && d!=0 && (p==m || std::abs(d)<std::abs(coefficients[p])))p=i;
        }
        if(p==m) {
            if(solid)throw TPNumericalError("Dependent condensed phases");
            return;
        }
        used[p]=true;
        pinned[p]=solid;
        for(Index i=0;i<m;++i)if(i!=p && coefficients[i]!=0)
            eliminate(rows[i],rows[p],coefficients[p],coefficients[i]);
    };
    for(Index k:phases)pivot(*solids.species[k],true);
    std::vector<Index> order(weights.size());
    std::iota(order.begin(),order.end(),Index{0});
    for(double w:weights)if(!std::isfinite(w))throw TPNumericalError("Invalid trial gas weight");
    std::stable_sort(order.begin(),order.end(),[&](Index a,Index b){
        if(req.budget)req.budget->checkpoint();
        return weights[a]>weights[b];
    });
    for(Index k:order) {
        if(std::all_of(used.begin(),used.end(),[](bool v){return v;}))break;
        pivot(*gases.species[k],false);
    }
    PhaseBalances result;
    for(Index i=0;i<m;++i) {
        if(req.budget)req.budget->checkpoint();
        // Project the whole feed and every pinned species in one sum.
        // Subtracting separately rounded elemental remainders can create
        // oxygen when, for example, FIX binds Mg and O in equal amounts.
        const double target=pinned_feed ?
            fixed_feed_target(Vector(rows[i].begin(),rows[i].begin()+active.size()),
                              pinned_feed->original,active,pinned_feed->fixed,include_charge?rows[i].back():0.) :
            projected_feed(rows[i],feed);
        PairedPhase balance{i,target,{},{}};
        const auto append=[&](const auto& species,Vector& coefficients) {
            coefficients.reserve(species.size());
            for(const auto* s:species) {
                if(req.budget)req.budget->checkpoint();
                coefficients.push_back(coefficient(rows[i],*s));
            }
        };
        append(gases.species,balance.difference);
        append(solids.species,balance.solid_difference);
        // Newton needs an independent equation for each unknown. When
        // verifying an output after DEL, allow a redundant equation only
        // if it reduces exactly to 0=0 for the entire candidate set.
        if(!used[i] && !weights.empty()) {
            const auto nonzero=[](double x){return x!=0;};
            if(mode!=PhaseBalanceMode::verify || balance.target!=0 ||
               std::any_of(balance.difference.begin(),balance.difference.end(),nonzero) ||
               std::any_of(balance.solid_difference.begin(),balance.solid_difference.end(),nonzero))
                throw TPNumericalError("Incomplete phase balance basis");
        }
        balance.direction=std::move(rows[i]);
        (pinned[i]?result.condensed:result.vapor).push_back(std::move(balance));
    }
    return result;
}

std::optional<Index> PhaseBalances::required_solid() const {
    // When all gases contribute to one side of a projected balance,
    // a sole solid on the other side must be present. Active solids
    // have already been eliminated from the vapor rows.
    for(const auto& row:vapor) {
        bool positive=row.target<0,negative=row.target>0;
        for(double d:row.difference) {positive|=d>0;negative|=d<0;}
        if(positive==negative)continue;
        std::optional<Index> only;
        for(Index i=0;i<row.solid_difference.size();++i) {
            const double d=row.solid_difference[i];
            if(positive ? d>=0 : d<=0)continue;
            if(only) {only.reset();break;}
            only=i;
        }
        if(only)return only;
    }
    return std::nullopt;
}

bool PhaseBalances::determines_vapor() const {
    return std::any_of(vapor.begin(),vapor.end(),[](const auto& row){return row.target!=0;});
}

PhaseBalances::VaporBounds PhaseBalances::vapor_bounds(const Vector& fractions,
                                                       const std::vector<Index>& phases) const {
    // n_solid = (target - n_vapor * projected) / d. With all potentials
    // pinned, each solid limits either increasing or decreasing vapor.
    VaporBounds bounds{{phases.size(),std::numeric_limits<double>::infinity()},{phases.size(),0.}};
    for(const auto& row:condensed) {
        const double projected=std::inner_product(row.difference.begin(),row.difference.end(),fractions.begin(),0.);
        for(Index k=0;k<phases.size();++k) {
            const double d=row.solid_difference[phases[k]];
            if(!d || !projected)continue;
            const double trial=row.target/projected;
            if(projected/d>0 && trial>0 && trial<bounds.upper.moles)bounds.upper={k,trial};
            if(projected/d<0 && trial>bounds.lower.moles)bounds.lower={k,trial};
        }
    }
    if(bounds.upper.phase_index==phases.size())throw TPNumericalError("No solid can supply the vapor");
    return bounds;
}

bool PhaseBalances::exchange(Index entering,std::vector<Index>& phases,Vector& state,Index start) const {
    for(const auto& row:vapor)if(row.solid_difference[entering]!=0)return false;
    // The new phase lies in the span of those already active. Exchange
    // it for the first phase exhausted along that reaction instead of
    // adding a dependent equation to the Newton system.
    Index leave=phases.size();
    double extent=std::numeric_limits<double>::infinity();
    Vector reaction(phases.size());
    for(const auto& row:condensed)for(Index k=0;k<phases.size();++k) {
        const double current=row.solid_difference[phases[k]];
        if(!current)continue;
        reaction[k]=row.solid_difference[entering]/current;
        if(reaction[k]>0 && state[start+k]/reaction[k]<extent) {
            leave=k;
            extent=state[start+k]/reaction[k];
        }
    }
    if(leave==phases.size())throw TPNumericalError("No feasible phase exchange");
    for(Index k=0;k<phases.size();++k)state[start+k]-=extent*reaction[k];
    phases[leave]=entering;
    state[start+leave]=extent;
    return true;
}
} // namespace ethermo::detail
