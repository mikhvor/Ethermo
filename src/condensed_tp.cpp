#include "condensed_tp.hpp"
#include "phase_balances.hpp"
#include "ion_ideal_equilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace ethermo::detail {
namespace {
using Vector=std::vector<double>;
using Matrix=std::vector<Vector>;
constexpr double tolerance=1e-10;
constexpr double eps=64*std::numeric_limits<double>::epsilon();

void check(const CalculationBudget* budget) {
    if(budget)budget->checkpoint();
}

bool equal_within_roundoff(double a,double b) {
    return a>0 && b>0 && std::isfinite(a) && std::isfinite(b) &&
           std::nextafter(std::nextafter(a,b),b)==b;
}

double dot(const Vector& a,const Vector& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

Vector column(const Species& s,const std::vector<int>& active) {
    Vector a;
    a.reserve(active.size());
    for(int e:active)a.push_back(s.atoms[e]);
    return a;
}

// Directions orthogonal to the active stoichiometries change the element
// potentials without changing the chemical potential of any present phase.
Vector orthogonal(Vector a,const Matrix& basis) {
    for(int pass=0;pass<2;++pass)for(const auto& row:basis) {
        const double projection=dot(row,a);
        for(size_t i=0;i<a.size();++i)a[i]-=projection*row[i];
    }
    return a;
}

bool add_equation(const Vector& a,double g,Matrix& basis,Vector& lambda) {
    auto v=orthogonal(a,basis);
    const double length=std::sqrt(dot(v,v));
    if(!std::isfinite(length) || !(length>1e-12*std::sqrt(dot(a,a))))return false;
    const double delta=(g-dot(a,lambda))/length;
    if(!std::isfinite(delta))return false;
    for(size_t i=0;i<a.size();++i) {
        v[i]/=length;
        lambda[i]+=v[i]*delta;
    }
    basis.push_back(std::move(v));
    return true;
}

// Linear Gibbs minimization over pure condensed phases. The initial basis
// has one artificial variable per element. Each pivot first minimizes
// their sum, then Gibbs energy at that same sum (lexicographic costs).
// Accept a proposed basis only after checking the original balances,
// all phase inequalities and gas stability separately.
bool condensed_basis(const Matrix& atoms,const Vector& g,const Vector& inventory,
                     Vector& amounts,unsigned& iterations,unsigned limit,const CalculationBudget* budget,
                     std::vector<size_t>* final_basis=nullptr) {
    const auto m=inventory.size(), n=g.size();
    if(m==1) {
        size_t best=0;
        for(size_t j=1;j<n;++j)if(g[j]/atoms[j][0]<g[best]/atoms[best][0])best=j;
        amounts[best]=inventory[0]/atoms[best][0];
        return true;
    }
    const double seed_tolerance=final_basis ? eps * (*std::max_element(inventory.begin(),inventory.end())) : 0.;
    Matrix rows(m,Vector(n+m+1,0));
    std::vector<size_t> basis(m);
    for(size_t i=0;i<m;++i) {
        check(budget);
        for(size_t j=0;j<n;++j)rows[i][j]=atoms[j][i];
        basis[i]=n+i;
        rows[i][n+i]=1;
        rows[i].back()=inventory[i];
    }
    while(iterations<limit) {
        check(budget);
        // Bland's rule for the entering and leaving variables.
        size_t enter=n+m;
        for(size_t j=0;j<n+m;++j) {
            if(std::find(basis.begin(),basis.end(),j)!=basis.end())continue;
            double unmet=j<n?0:1, cost=j<n?g[j]:0;
            for(size_t i=0;i<m;++i) {
                if(basis[i]>=n)unmet-=rows[i][j];
                else cost-=rows[i][j]*g[basis[i]];
            }
            if(unmet < -eps || (std::abs(unmet)<=eps && cost < -eps)) {
                enter=j;
                break;
            }
        }
        if(enter==n+m) {
            if(final_basis)*final_basis=basis;
            for(size_t i=0;i<m;++i) {
                if(basis[i]<n)amounts[basis[i]]=rows[i].back();
                else if(std::abs(rows[i].back())>eps*inventory[basis[i]-n])return false;
            }
            return true;
        }
        size_t leave=m;
        double minimum=std::numeric_limits<double>::infinity();
        for(size_t i=0;i<m;++i) {
            if(rows[i][enter]<=eps)continue;
            const double ratio=rows[i].back()/rows[i][enter];
            if(!std::isfinite(ratio) || ratio<0)return false;
            if(leave==m || ratio<minimum || (ratio==minimum && basis[i]<basis[leave])) {
                minimum=ratio;
                leave=i;
            }
        }
        if(leave==m)return false;
        auto& pivot=rows[leave];
        const double divisor=pivot[enter];
        for(auto& v:pivot)v/=divisor;
        for(size_t i=0;i<m;++i)if(i!=leave) {
            check(budget);
            const double multiple=rows[i][enter];
            for(size_t k=0;k+1<pivot.size();++k)rows[i][k]-=multiple*pivot[k];
            // Normalizing a stoichiometric feed to one kg can leave a
            // rounding remainder after a pivot. A spurious second phase
            // would pin a free element potential and prevent certification.
            // Compare the two quantities being subtracted, never a phase
            // amount against a threshold based on the total feed.
            auto& available=rows[i].back();
            const double used=multiple*pivot.back();
            if(equal_within_roundoff(available,used))available=0;
            else available-=used;
            // Only a trial basis may absorb a negative pivot remainder
            // at roundoff. Its projected balances use the original feed.
            if(available<0 && -available<=seed_tolerance)
                available=0;
            rows[i][enter]=0;
        }
        basis[leave]=enter;
        ++iterations;
    }
    return false;
}

double log_sum(double x,double y) {
    if(x==-std::numeric_limits<double>::infinity())return y;
    const auto hi=std::max(x,y);
    return hi+std::log1p(std::exp(std::min(x,y)-hi));
}

// Compute the pressure of the whole incipient gas, including the electron.
// When there are residual degrees of freedom the derivative of log Z with
// respect to lambda is the gas's mean atomic composition at charge balance.
struct GasTest {
    double affinity,margin;
    Vector gradient;
};
GasTest gas_test(const Request& req,const std::vector<IonGasMember>& members,const Vector& lambda) {
    const double absent=-std::numeric_limits<double>::infinity();
    const double log_p=std::log(req.pressure_Pa)-std::log(standard_pressure);
    double margin=std::max(tolerance,eps*(1+std::abs(log_p)));
    Vector weights;
    double positive=absent,negative=absent,logz=absent;
    bool single=true;
    for(const auto& s:members) {
        check(req.budget);
        double bound=1+std::abs(s.g_rt);
        for(size_t i=0;i<lambda.size();++i)bound+=std::abs(s.atoms[i]*lambda[i]);
        const double w=dot(s.atoms,lambda)-s.g_rt;
        if(!std::isfinite(w) || !std::isfinite(bound))throw TPNumericalError("Absent gas potential is not representable");
        margin=std::max(margin,eps*bound);
        weights.push_back(w);
        single&=s.charge>=-1 && s.charge<=1;
        auto& group=s.charge>0?positive:s.charge<0?negative:logz;
        group=log_sum(group,w);
    }
    if(!single) {
        logz=neutral_gas_log_z(members,lambda,req.budget,weights);
    } else if(req.ionized) {
        // At neutrality S+ exp(psi) = S- exp(-psi) = sqrt(S+ S-).
        const double psi=.5*negative-.5*positive;
        logz=log_sum(logz,std::log(2.)+(.5*positive+.5*negative));
        for(size_t j=0;j<weights.size();++j)weights[j]+=members[j].charge*psi;
    }
    if(!members.empty() && !std::isfinite(logz))throw TPNumericalError("Absent gas stability is not representable");
    Vector gradient(lambda.size());
    for(size_t j=0;j<weights.size();++j) {
        check(req.budget);
        const double x=std::exp(weights[j]-logz);
        for(size_t i=0;i<lambda.size();++i)gradient[i]+=x*members[j].atoms[i];
    }
    return {logz-log_p,margin,std::move(gradient)};
}

// With fewer present phases than elements (e.g. just NaCl for equal Na
// and Cl inventories) element potentials are not unique. Project onto a
// violated supporting halfspace of the convex gas or pure-phase inequality.
// A step is only a trial. Require a strict certificate at one common lambda.
bool certify(const Request& req,const Matrix& atoms,const Vector& g,const Vector& amounts,
             const std::vector<IonGasMember>& members,const Matrix& basis,Vector& lambda,
             unsigned& iterations,unsigned limit,double& residual) {
    Vector previous;
    for(unsigned sweep=0;sweep<96;++sweep) {
        const auto gas=gas_test(req,members,lambda);
        double violation=gas.affinity, margin=gas.margin;
        const Vector* constraint=&gas.gradient;
        residual=0;
        for(size_t j=0;j<atoms.size();++j) {
            check(req.budget);
            const auto& a=atoms[j];
            const double affinity=dot(a,lambda)-g[j];
            if(!std::isfinite(affinity))return false;
            if(amounts[j]>0) {
                residual=std::max(residual,std::abs(affinity));
                continue;
            }
            double bound=1+std::abs(g[j]);
            for(size_t i=0;i<lambda.size();++i)bound+=std::abs(a[i]*lambda[i]);
            const double uncertainty=std::max(tolerance,eps*bound);
            if(!std::isfinite(uncertainty))return false;
            if(affinity+uncertainty>violation+margin) {
                constraint=&a;
                violation=affinity;
                margin=uncertainty;
            }
        }
        if(residual>tolerance)return false;
        if(violation < -margin)return true;
        auto direction=orthogonal(*constraint,basis);
        double norm2=dot(direction,direction);
        if(basis.size()==lambda.size() || norm2<=1e-24*dot(*constraint,*constraint)) {
            if(violation>margin)return false;
            if(constraint==&gas.gradient)
                throw TPPhaseSearchError(TPPhaseSearchError::Kind::gas_stability,
                                         "Gas phase stability is numerically indeterminate");
            throw TPPhaseSearchError(TPPhaseSearchError::Kind::condensed_stability,
                                     "Condensed phase stability is numerically indeterminate");
        }
        if(iterations>=limit)return false;
        // Avoid slow alternation between two almost opposing planes.
        // Preserve the last linear inequality when its tangent still
        // provides a direction to improve the current constraint.
        Vector next;
        if(constraint!=&gas.gradient) {
            next=direction;
            for(double& v:next)v/=std::sqrt(norm2);
        }
        if(!previous.empty() && dot(previous,direction)<0) {
            auto tangent=orthogonal(direction,{previous});
            const double tangent2=dot(tangent,tangent);
            if(tangent2>1e-12*norm2) {
                direction=std::move(tangent);
                norm2=tangent2;
            }
        }
        previous=std::move(next);
        const double step=(violation+8*margin)/norm2;
        if(!std::isfinite(step))return false;
        for(size_t i=0;i<lambda.size();++i)lambda[i]-=step*direction[i];
        ++iterations;
    }
    return false;
}
} // namespace

bool independent_neutral_species(const std::vector<const Species*>& phases,const ElementVector& inventory) {
    std::vector<int> active;
    for(size_t e=0;e<inventory.size();++e)if(inventory[e]>0)active.push_back(static_cast<int>(e));
    if(phases.empty() || phases.size()>active.size())return false;
    Matrix basis;
    Vector lambda(active.size());
    for(const auto* phase:phases)
        if(phase->charge || !add_equation(column(*phase,active),0,basis,lambda))return false;
    return true;
}

bool independent_condensates(const std::vector<const Species*>& phases,const ElementVector& inventory) {
    return std::all_of(phases.begin(),phases.end(),[](auto* phase){return phase->condensed;}) &&
           independent_neutral_species(phases,inventory);
}

std::vector<size_t> saturation_order(const Request& req,const std::vector<int>& coupled,
                                     PhaseCandidates gases,PhaseCandidates solids,
                                     unsigned& iterations,unsigned limit) {
    Matrix atoms;
    Vector feed,costs=solids.g_rt;
    for(int e:coupled)feed.push_back(req.element_moles[e]);
    for(const auto* phase:solids.species) {
        check(req.budget);
        atoms.push_back(column(*phase,coupled));
    }
    // A small excess may require a gas even in the linear approximation.
    // Independent carriers do not participate in this reduced problem.
    for(size_t j=0;j<gases.species.size();++j) {
        check(req.budget);
        if(gases.species[j]->charge)continue;
        auto gas=column(*gases.species[j],coupled);
        if(dot(gas,gas)==0)continue;
        atoms.push_back(std::move(gas));
        costs.push_back(gases.g_rt[j]);
    }
    Vector amounts(atoms.size());
    if(!condensed_basis(atoms,costs,feed,amounts,iterations,limit,req.budget))return {};
    for(double n:amounts)if(!std::isfinite(n) || n<0)return {};
    std::vector<size_t> order(solids.species.size());
    std::iota(order.begin(),order.end(),size_t{0});
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return amounts[a]>amounts[b];});
    if(order.size()<2 || amounts[order[1]]==0)return {};
    return order;
}

// When the vapor is dominated by one species, fitting all gases and
// solids at once can virtually eliminate an element before the first
// Newton step. Minimize a linear approximation using neutral gases as
// additional pure phases. Only the starting point uses this approximation.
std::optional<SaturationCandidate> condensed_gas_seed(const Request& req,const std::vector<int>& active,
                                                    PhaseCandidates gases,PhaseCandidates solids,
                                                    unsigned max_iterations,SeedMode mode) {
    const bool projected=mode!=SeedMode::standard;
    if(active.size()<2 || solids.species.empty() || (!projected && !req.fixed_species.empty()))return {};
    Vector feed;
    for(int e:active)feed.push_back(req.element_moles[e]);
    const double scale=*std::max_element(feed.begin(),feed.end());
    const auto log_pressure=[&](double n) {
        return req.volume_m3 ? std::log(n)+std::log(gas_constant)+std::log(req.temperature_K)
                            -std::log(*req.volume_m3)-std::log(standard_pressure)
                            : std::log(req.pressure_Pa)-std::log(standard_pressure);
    };
    Matrix atoms;
    Vector costs=solids.g_rt;
    for(const auto* phase:solids.species) {
        check(req.budget);
        atoms.push_back(column(*phase,active));
    }
    const size_t first_gas=atoms.size();
    for(size_t i=0;i<gases.species.size();++i) {
        check(req.budget);
        if(gases.species[i]->charge)continue;
        atoms.push_back(column(*gases.species[i],active));
        costs.push_back(gases.g_rt[i]+log_pressure(scale));
    }
    SaturationCandidate seed;
    Vector amounts(atoms.size());
    std::vector<size_t> lp_basis;
    if(!condensed_basis(atoms,costs,feed,amounts,seed.iterations,max_iterations,req.budget,
                        projected?&lp_basis:nullptr))return {};
    // Tiny basic variables are poor initial estimates: taking their
    // logarithms can over-saturate another vapor by many orders of
    // magnitude. Keep their dual constraints for the initial potentials.
    if(projected)for(double& n:amounts)if(n>=0 && n<=eps*scale)n=0;
    double gas=std::accumulate(amounts.begin()+first_gas,amounts.end(),0.);
    const bool gas_seeded=gas>0;
    if(projected && gas==0)gas=scale;
    if(!(gas>0) || !std::isfinite(gas))return {};
    Matrix basis;
    seed.potentials.resize(active.size());
    seed.log_gas_moles=std::log(gas);
    for(size_t j=0;j<amounts.size();++j) {
        check(req.budget);
        if(amounts[j]==0)continue;
        if(!(amounts[j]>0))return {};
        double mu=costs[j];
        if(j<first_gas)seed.solids.emplace_back(j,amounts[j]);
        else mu+=log_pressure(gas)-log_pressure(scale)+std::log(amounts[j])-seed.log_gas_moles;
        if(!add_equation(atoms[j],mu,basis,seed.potentials))return {};
    }
    // A stoichiometric mixture can leave multiple independent directions
    // unspecified. Zero basic columns supply starting potentials only.
    // They never imply the presence of the corresponding phase.
    for(const auto j:lp_basis) {
        check(req.budget);
        if(j>=amounts.size() || amounts[j]!=0)continue;
        // A zero basic gas must not start at the full mixture pressure
        // in addition to the abundant carrier already present.
        const double mu=j>=first_gas && !req.volume_m3 && gas_seeded ?
            costs[j]-std::log(static_cast<double>(gases.species.size())) : costs[j];
        if(!add_equation(atoms[j],mu,basis,seed.potentials))return {};
    }
    // A zero artificial variable may leave one potential undetermined.
    // Complete just the initial estimate using an independent column.
    // No corresponding amount is assumed in the equilibrium solve.
    if(mode==SeedMode::complete_basis && basis.size()+1==active.size())
        for(size_t j=0;j<atoms.size();++j) {
            check(req.budget);
            if(amounts[j]==0 && add_equation(atoms[j],costs[j],basis,seed.potentials))break;
        }
    if(basis.size()!=active.size() || (!projected && seed.solids.empty()))return {};
    return seed;
}

std::optional<ProjectedSolutionSeed> projected_solution_seed(
    const Request& req,const std::vector<int>& active_elements,size_t coupled_count,
    PhaseCandidates gases,PhaseCandidates solids,const std::vector<size_t>& groups,double scale) {
    // Exactly one extra component across nonempty groups means a single
    // binary solution. An independent monatomic carrier guarantees vapor.
    if(coupled_count<=3 || coupled_count>=active_elements.size() || groups.empty() ||
       groups.size()!=solids.species.size() || groups.back()+1!=groups.size())return {};
    for(int e:active_elements) {
        check(req.budget);
        if(std::none_of(gases.species.begin(),gases.species.end(),[e](const Species* s) {
            return !s->charge && s->atoms[e]==1 &&
                std::count_if(s->atoms.begin(),s->atoms.end(),[](double n){return n>0;})==1;
        }))return {};
    }
    // Only the linear estimate omits charged gases. Restore the original
    // groups before the first full Newton step and all stability checks.
    auto seed=condensed_gas_seed(req,active_elements,gases,solids,1000,SeedMode::projected);
    if(!seed)return {};
    ProjectedSolutionSeed out;
    out.potentials=std::move(seed->potentials);
    out.iterations=seed->iterations;
    out.phase_amounts.resize(groups.back()+1);
    out.phase_amounts[0]=std::exp(seed->log_gas_moles-std::log(scale));
    for(const auto& [j,amount]:seed->solids) {
        check(req.budget);
        out.phase_amounts[groups[j]]+=amount/scale;
    }
    for(size_t k=0;k<out.phase_amounts.size();++k) {
        if(!std::isfinite(out.phase_amounts[k]) || out.phase_amounts[k]<0)return {};
        if(out.phase_amounts[k]>0)out.active.push_back(k);
    }
    if(!(out.phase_amounts[0]>0) || out.active.size()>active_elements.size())return {};
    return out;
}

// The simplex can round a basic amount to zero even when its sign
// determines whether a vapor is needed. Recompute the right-hand side
// in the final basis. Dual simplex pivots repair negative basic amounts
// while preserving the original reduced-cost ordering.
static bool refine_condensed_basis(const Request& req,const std::vector<int>& active,
                                   PhaseCandidates solids,std::vector<size_t>& columns,
                                   Vector& amounts,unsigned& iterations,unsigned limit) {
    const auto n=amounts.size();
    columns.erase(std::remove_if(columns.begin(),columns.end(),[&](size_t k){return k>=n;}),columns.end());
    while(iterations<limit) {
        check(req.budget);
        PhaseBalances rows;
        try {
            rows=phase_balances(req,active,{{},{}},solids,columns,{});
        } catch(const TPNumericalError&) {
            // Non-integral user tables still use the general test below.
            return true;
        }
        // A zero artificial basic variable can hide an excess at the
        // scale of one input ulp. With one independent balance left,
        // try its lowest-cost compatible solid before requiring vapor.
        const bool incomplete=rows.determines_vapor();
        if(incomplete && rows.vapor.size()!=1)return false;
        size_t leave=n;
        const PairedPhase* leaving_row=nullptr;
        Vector trial(n);
        for(const auto& row:rows.condensed)for(size_t k:columns) {
            const double a=row.solid_difference[k];
            if(!a)continue;
            trial[k]=row.target/a;
            if(trial[k]<0 && k<leave) {leave=k;leaving_row=&row;}
        }
        // A missing column can also change the sign of a basic amount.
        // Fill it first, then test every amount in the completed basis.
        if(incomplete)leaving_row=&rows.vapor.front();
        if(!leaving_row) {
            amounts=std::move(trial);
            return true;
        }
        double minimum=std::numeric_limits<double>::infinity();
        size_t enter=n;
        for(size_t j=0;j<n;++j) {
            check(req.budget);
            const auto& d=leaving_row->solid_difference;
            const double step=incomplete ? (leaving_row->target>0 ? d[j] : -d[j]) : -d[j]/d[leave];
            if(step<=0)continue;
            double cost=solids.g_rt[j];
            for(const auto& row:rows.condensed)for(size_t k:columns) {
                const double a=row.solid_difference[k];
                if(a)cost-=solids.g_rt[k]*(row.solid_difference[j]/a);
            }
            if(cost/step<minimum) {minimum=cost/step;enter=j;}
        }
        if(enter==n)return false;
        if(incomplete)columns.push_back(enter);
        else *std::find(columns.begin(),columns.end(),leave)=enter;
        ++iterations;
    }
    return false;
}

std::optional<Result> try_condensed_tp(const Request& req,const std::vector<int>& active,
                                       PhaseCandidates gases,PhaseCandidates solids,
                                       unsigned max_iterations) {
    Vector inventory;
    for(int e:active) {
        check(req.budget);
        if(std::none_of(solids.species.begin(),solids.species.end(),
                        [e](const Species* s){return s->atoms[e]>0;}))return std::nullopt;
        inventory.push_back(req.element_moles[e]);
    }
    Matrix atoms;
    for(const auto* s:solids.species) {
        check(req.budget);
        atoms.push_back(column(*s,active));
    }
    Vector amounts(atoms.size()),lambda(active.size()),totals(active.size());
    unsigned iterations=0;
    std::vector<size_t> columns;
    const bool project=active.size()>=3 && !gases.species.empty();
    if(!condensed_basis(atoms,solids.g_rt,inventory,amounts,iterations,max_iterations,req.budget,
                        project?&columns:nullptr))return std::nullopt;
    if(project && !refine_condensed_basis(req,active,solids,columns,amounts,iterations,max_iterations))
        return std::nullopt;
    Matrix basis;
    for(size_t j=0;j<atoms.size();++j) {
        check(req.budget);
        if(amounts[j]==0)continue;
        if(!std::isfinite(amounts[j]) || amounts[j]<std::numeric_limits<double>::min() ||
           !add_equation(atoms[j],solids.g_rt[j],basis,lambda))return std::nullopt;
        for(size_t i=0;i<active.size();++i)totals[i]+=atoms[j][i]*amounts[j];
    }
    for(size_t i=0;i<active.size();++i) {
        if(!std::isfinite(totals[i]) || std::abs(totals[i]-inventory[i])>eps*inventory[i])return std::nullopt;
        // A single binary solid cannot absorb an excess of either element.
        // Compare with the original inventory, since intermediate pivots
        // can amplify a harmless rounding remainder in a stoichiometric feed.
        if(active.size()==2 && basis.size()==1 && !equal_within_roundoff(totals[i],inventory[i]))
            return std::nullopt;
    }

    std::vector<IonGasMember> members;
    for(size_t j=0;j<gases.species.size();++j) {
        check(req.budget);
        const auto& s=*gases.species[j];
        members.push_back({column(s,active),s.charge,gases.g_rt[j]});
    }
    double residual=0;
    if(!certify(req,atoms,solids.g_rt,amounts,members,basis,lambda,iterations,max_iterations,residual))
        return std::nullopt;
    if(!max_iterations)throw TPNumericalError("Equilibrium did not converge within 0 iterations");
    Result result{req.temperature_K,req.pressure_Pa,{}, {},residual,iterations,{}};
    result.input_element_moles=req.element_moles;
    result.ionized=req.ionized;
    for(size_t i=0;i<active.size();++i)result.element_residuals_mol[active[i]]=totals[i]-inventory[i];
    for(const auto* gas:gases.species)result.amounts.push_back({gas->name,false,0,gas->charge});
    auto& p=result.properties;
    for(size_t j=0;j<amounts.size();++j) {
        check(req.budget);
        const auto& s=*solids.species[j];
        const double n=amounts[j];
        result.amounts.push_back({s.name,true,n});
        if(n==0)continue;
        const auto prop=nasa_properties(s,req.temperature_K);
        p.enthalpy_J+=n*prop.h_J_mol;
        p.entropy_J_per_K+=n*prop.s_J_mol_K;
        p.frozen_heat_capacity_J_per_K+=n*prop.cp_J_mol_K;
    }
    p.gibbs_energy_J=p.enthalpy_J-req.temperature_K*p.entropy_J_per_K;
    p.ideal_gas_volume_m3=0; // Actual condensed volume is unavailable.
    if(!std::isfinite(p.enthalpy_J) || !std::isfinite(p.entropy_J_per_K) ||
       !std::isfinite(p.frozen_heat_capacity_J_per_K) || !std::isfinite(p.gibbs_energy_J))
        throw TPNumericalError("Condensed phase properties are not representable");
    check(req.budget);
    return result;
}

} // namespace ethermo::detail
