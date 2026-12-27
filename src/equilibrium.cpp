#include "thermo.hpp"
#include "equilibrium_probe.hpp"
#include "fixed_charge_check.hpp"
#include "centered_determinant.hpp"
#include "ideal_equilibrium.hpp"
#include "ion_ideal_equilibrium.hpp"
#include "mx_tv.hpp"
#include "condensed_tp.hpp"
#include "condensed_tv.hpp"
#include "phase_balances.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {

using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;
struct SingularMatrix final : std::runtime_error { using std::runtime_error::runtime_error; };
struct SingularNewton final : TPPhaseSearchError {
    explicit SingularNewton(const std::string& message) : TPPhaseSearchError(Kind::singular,message) {}
};
struct NewtonLimit final : TPPhaseSearchError {
    explicit NewtonLimit(const std::string& message) : TPPhaseSearchError(Kind::stalled,message) {}
};

inline void checkpoint(const CalculationBudget* budget) {
    if (budget) budget->checkpoint();
}

const Species& find_species_with_budget(const std::vector<Species>& data, const std::string& name,
                                       const CalculationBudget* budget) {
    if (!budget) return find_species(data,name);
    for (const auto& species:data) {
        checkpoint(budget);
        if (species.name==name) return species;
    }
    throw std::runtime_error("Unknown or unavailable species: "+name);
}

Vector linear_solve(Matrix a, Vector b, const CalculationBudget* budget) {
    checkpoint(budget);
    const size_t n = b.size();
    for (size_t j = 0; j < n; ++j) {
        checkpoint(budget);
        size_t pivot = j;
        for (size_t i = j + 1; i < n; ++i)
            if (std::abs(a[i][j]) > std::abs(a[pivot][j])) pivot = i;
        if (!std::isfinite(a[pivot][j]) || std::abs(a[pivot][j]) < 1e-15)
            throw SingularMatrix("Numerically singular equilibrium system; solution was not established");
        std::swap(a[pivot], a[j]);
        std::swap(b[pivot], b[j]);
        for (size_t i = j + 1; i < n; ++i) {
            checkpoint(budget);
            const double factor = a[i][j]/a[j][j];
            for (size_t k = j; k < n; ++k) a[i][k] -= factor*a[j][k];
            b[i] -= factor*b[j];
        }
    }
    Vector x(n);
    for (size_t i = n; i-- > 0;) {
        checkpoint(budget);
        double value = b[i];
        for (size_t j = i + 1; j < n; ++j) value -= a[i][j]*x[j];
        x[i] = value/a[i][i];
        if (!std::isfinite(x[i])) throw std::runtime_error("Non-finite equilibrium step");
    }
    return x;
}

struct Model {
    const Request& req;
    std::vector<int> active_elements;
    std::vector<const Species*> gases;
    std::vector<const Species*> solids;
    Vector gas_g;
    Vector solid_g;
    double scale;
    double fixed_gas_moles{};
    double fixed_positive_charge{}, fixed_negative_charge{};
};

// The least-squares fit to vapor clusters can overwhelm an independent
// carrier gas at low temperature. For a pure phase, its potential per
// atom bounds the element potential. Keep the gas-only seed unchanged.
void bound_vapor_seed(const Model& model, Vector& x) {
    const auto& active = model.active_elements;
    if (active.size() < 2) return;
    const auto& atoms = model.solids.front()->atoms;
    const auto present = [&](int e){return atoms[e] > 0;};
    if (std::count_if(active.begin(),active.end(),present) != 1) return;
    const auto it = std::find_if(active.begin(),active.end(),present);
    for (const auto* gas : model.gases) {
        checkpoint(model.req.budget);
        if (gas->atoms[*it] == 0) continue;
        for (int e : active) if (e != *it && gas->atoms[e] > 0) return;
    }
    double& potential = x[it-active.begin()];
    potential = std::min(potential,model.solid_g.front()/atoms[*it]);
}

// A positive inventory difference A-B requires at least one carrier with
// more A than B. If the sole such carrier is a condensate, a gas-only
// Newton start cannot satisfy the balances. Use the residual after FIX.
std::optional<size_t> required_condensate(const Model& model) {
    const auto& free=model.req.element_moles;
    for(int a:model.active_elements)for(int b:model.active_elements) {
        if(free[a]<=free[b])continue;
        const auto carrier=[&](const Species* species) {
            checkpoint(model.req.budget);
            return species->atoms[a]>species->atoms[b];
        };
        if(std::any_of(model.gases.begin(),model.gases.end(),carrier))continue;
        std::optional<size_t> only;
        for(size_t i=0;i<model.solids.size();++i)if(carrier(model.solids[i])) {
            if(only) {only.reset();break;}
            only=i;
        }
        if(only)return only;
    }
    return std::nullopt;
}

struct Evaluation {
    Vector residual;
    Matrix jacobian;
    Vector fractions;
    double gas_moles;
    double log_partition;
};

// The solver normalizes free gases separately. An independent fixed
// carrier can dilute a normal free fraction below the reporting range.
bool gas_trace(const Evaluation& state,size_t i,double mixture_moles=0.) {
    constexpr double minimum=std::numeric_limits<double>::min();
    const double n=state.gas_moles*state.fractions[i];
    return state.fractions[i]<minimum || n<minimum || (mixture_moles>0 && n/mixture_moles<minimum);
}

// Subnormal fractions can change log(n_i/n_g) by O(1). Keep the species
// names so a failed refinement does not hide this behind a singular pivot.
std::string gas_range_error(const Model& model,const Evaluation& state,double mixture_moles=0.) {
    std::string names;
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        if(!gas_trace(state,i,mixture_moles) && std::isfinite(state.gas_moles*state.fractions[i]))continue;
        if(!names.empty())names+=", ";
        names+=model.gases[i]->name;
    }
    if(names.empty())return {};
    return "Gas species fraction underflow in converged state for "+names+". No validated result";
}

bool unresolved_charges(const Model& model,const Evaluation& state) {
    for(size_t s=0;s<model.gases.size();++s) {
        checkpoint(model.req.budget);
        if(model.gases[s]->charge && state.gas_moles*state.fractions[s]>=std::numeric_limits<double>::min())
            return false;
    }
    return true;
}

double gas_log_weight(const Model& model,const Vector& x,size_t i) {
    const auto& active=model.active_elements;
    double value=-model.gas_g[i];
    for(size_t j=0;j<active.size();++j)value+=model.gases[i]->atoms[active[j]]*x[j];
    if(model.req.ionized)value+=model.gases[i]->charge*x[active.size()+1];
    return value;
}

// For any pair of elements, two independent gas formulas u,v bound an omitted
// composition t in *every* projected balance. In t = a u + b v, Cramer's
// rule bounds |a| and |b| by max(t)*max_count: the denominator is a
// nonzero integer, and each determinant subtracts nonnegative products.
// Keep all products exact and allow a factor of two for the log comparison.
template<class Below>
bool bounded_by_binary_gases(const Model& model,const Evaluation& state,
                             const ElementVector& t,size_t x,size_t y,double mixture_moles,
                             double electrons,const Below& below) {
    if(x==y)return false;
    constexpr double max_count=0x1p26;
    const auto eligible=[&](const ElementVector& atoms) {
        for(size_t e=0;e<element_count;++e) {
            if(!atoms[e])continue;
            if((e!=x && e!=y) || atoms[e]>max_count || atoms[e]!=std::floor(atoms[e]))return false;
        }
        return true;
    };
    if(!eligible(t))return false;
    const double factor=2*max_count*std::max(t[x],t[y]);
    const ElementVector* first=nullptr;
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        const auto& gas=*model.gases[i];
        if(gas_trace(state,i,mixture_moles) || gas.name=="e-" ||
           !below(factor,state.gas_moles*state.fractions[i]) || !eligible(gas.atoms))continue;
        // An ion plus its signed electron count has the same atom
        // vector as a neutral carrier. Bound both electron terms as
        // well as the trace's own charge before using such a pair.
        if(gas.charge && !below(4*factor*std::abs(double(gas.charge)),electrons))continue;
        if(!first)first=&gas.atoms;
        else if((*first)[x]*gas.atoms[y]!=(*first)[y]*gas.atoms[x])return true;
    }
    return false;
}

// Bound omitted atoms by resolved gases and each omitted
// charge by resolved electrons unless the entire plasma has
// a separately verified logarithmic balance. This bounds the omitted terms
// of any linear combination of balances, including trace projections.
// A small absolute amount alone is insufficient in a very dilute plasma.
bool negligible_trace(const Model& model,const Evaluation& state,size_t i,
                      double log_fraction,double log_pressure,bool all_charge_traces,double mixture_moles,
                      bool ion_carriers) {
    const auto& species=*model.gases[i];
    const double limit=std::log(std::numeric_limits<double>::epsilon()/model.gases.size());
    const double log_n=std::log(state.gas_moles)+log_fraction;
    if(!std::isfinite(log_n) || log_fraction>=limit || log_n>=limit)return false;
    const auto below=[&](double factor,double reference) {
        return reference>=std::numeric_limits<double>::min() && std::isfinite(reference) &&
            std::isfinite(factor) && (factor==0 || log_n+std::log(std::abs(factor))<limit+std::log(reference));
    };
    ElementVector atoms{},ions{};
    double electrons=0;
    for(size_t j=0;j<model.gases.size();++j) {
        checkpoint(model.req.budget);
        const auto& gas=*model.gases[j];
        const double n=state.gas_moles*state.fractions[j];
        if(gas_trace(state,j,mixture_moles))continue;
        if(gas.name=="e-")electrons=n;
        // A single neutral element has just one material balance. A
        // resolved X_k molecule carries at least one atom, so n is a
        // conservative lower bound on its contribution to that balance.
        if(model.active_elements.size()==1 && !model.req.ionized && model.solids.empty() &&
           model.req.fixed_species.empty()) {
            const int e=model.active_elements.front();
            if(gas.atoms[e]>=1)atoms[e]=std::max(atoms[e],n);
            continue;
        }
        const auto first=std::find(gas.atoms.begin(),gas.atoms.end(),1.);
        if(first!=gas.atoms.end() && std::count(gas.atoms.begin(),gas.atoms.end(),0.)==element_count-1) {
            const auto e=first-gas.atoms.begin();
            if(!gas.charge)atoms[e]=n;
            else if(gas.charge==1 || gas.charge==-1)ions[e]=std::max(ions[e],n);
        }
    }
    const double carrier_electrons=ion_carriers ? electrons : 0.;
    for(size_t e=0;e<element_count;++e) {
        if(!species.atoms[e] || below(species.atoms[e],atoms[e]))continue;
        // The same electron may be needed for multiple monatomic ions.
        if(below(species.atoms[e],ions[e]) && below(2*element_count*species.atoms[e],carrier_electrons))continue;
        // A spectator (e.g. Ar in CO2) need not participate in this bound.
        // Each candidate pair must span the entire trace formula, including
        // zeros outside the two selected elements.
        const bool bounded=std::any_of(model.active_elements.begin(),model.active_elements.end(),[&](int other) {
            return bounded_by_binary_gases(model,state,species.atoms,e,other,mixture_moles,carrier_electrons,below);
        });
        if(!bounded)return false;
        break;
    }
    // Reserve half the electron budget for the carriers above.
    if(species.charge && !all_charge_traces && !below((ion_carriers?2.:1.)*species.charge,electrons))return false;
    const auto properties=nasa_properties(species,model.req.temperature_K);
    const double entropy=properties.s_J_mol_K-gas_constant*(log_fraction+log_pressure);
    return below(properties.h_J_mol,1.) && below(properties.cp_J_mol_K,1.) &&
           below(entropy,1.) && below(entropy*model.req.temperature_K,1.);
}

double max_abs(const Vector& v) {
    double result = 0;
    for (double x : v) {
        if(!std::isfinite(x))return std::numeric_limits<double>::infinity();
        result = std::max(result, std::abs(x));
    }
    return result;
}

// If two elements are almost entirely bound in one stoichiometric ratio,
// subtracting their totals loses the free-atom balance. For a phase A_p B_q
// with the feed ratio, balance q*A - p*B in the gas. This cancels the phase
// and its vapor exactly without subtracting their large amounts.
using detail::PairedPhase;
struct HalideExchange {
    const Species* salt;
    PairedPhase balance;
    std::optional<PairedPhase> total;
    std::array<const Species*,2> saturated{};
};
struct LogGroup { double logsum; Vector mean; };
void center_paired_phase(const Model&,const std::vector<size_t>&,const PairedPhase&,const Vector&,Evaluation&,
                         std::optional<LogGroup>&);

Evaluation evaluate(const Model& model, const std::vector<size_t>& phases, const Vector& x,
                    const std::optional<PairedPhase>& pair=std::nullopt,
                    const std::optional<HalideExchange>& exchange=std::nullopt,
                    const detail::PhaseBalances* projected=nullptr) {
    checkpoint(model.req.budget);
    const size_t m = model.active_elements.size(), charge_index=m+1;
    const size_t phase_start=m+1+(model.req.ionized?1:0), size=phase_start+phases.size();
    const double ng = std::exp(x[m]);
    if (!std::isfinite(ng) || ng <= 0) throw std::runtime_error("Gas amount outside numerical range");
    Vector logweights(model.gases.size());
    double max_log = -std::numeric_limits<double>::infinity();
    for (size_t s = 0; s < model.gases.size(); ++s) {
        checkpoint(model.req.budget);
        const double value=gas_log_weight(model,x,s);
        logweights[s] = value;
        max_log = std::max(max_log, value);
    }
    double sum = 0;
    for (double value : logweights) {checkpoint(model.req.budget);sum += std::exp(value - max_log);}
    if (!std::isfinite(sum) || sum <= 0) throw std::runtime_error("Gas composition outside numerical range");
    const double logz = max_log + std::log(sum);
    Evaluation out{Vector(size, 0), Matrix(size, Vector(size, 0)), Vector(logweights.size()), ng,logz};
    auto& fractions=out.fractions;
    Vector mean(m, 0.0); double mean_charge=0;
    for (size_t s = 0; s < fractions.size(); ++s) {
        checkpoint(model.req.budget);
        // Trial element/charge potentials may temporarily put a species below
        // double's exponential range. Its contribution to these moments is
        // then negligible, while the independent log-sum-exp charge equation
        // can still recover it. The converged state is checked strictly below.
        fractions[s] = std::exp(logweights[s] - logz);
        // Most species contain just one or two of the active elements.
        // Accumulate the second moments in gas order, skipping zero rows.
        const auto& gas=*model.gases[s];
        for (size_t i = 0; i < m; ++i) {
            if(i && (i & 15u)==0)checkpoint(model.req.budget);
            const double atoms=gas.atoms[model.active_elements[i]];
            if(!atoms)continue;
            const double weight=fractions[s]*atoms;
            mean[i]+=weight;
            auto& row=out.jacobian[i];
            for(size_t j=0;j<m;++j)row[j]+=weight*gas.atoms[model.active_elements[j]];
            if(model.req.ionized)row[charge_index]+=weight*gas.charge;
        }
        if(model.req.ionized)mean_charge+=fractions[s]*gas.charge;
    }
    for (size_t i = 0; i < m; ++i) {
        checkpoint(model.req.budget);
        const int e = model.active_elements[i];
        const double b = model.req.element_moles[e];
        double amount = ng*mean[i];
        for (size_t k = 0; k < phases.size(); ++k)
            amount += x[phase_start+k]*model.scale*model.solids[phases[k]]->atoms[e];
        out.residual[i] = (amount-b)/b;
        out.jacobian[i][m] = ng*mean[i]/b;
        for (size_t k = 0; k < phases.size(); ++k)
            out.jacobian[i][phase_start+k] = model.scale*model.solids[phases[k]]->atoms[e]/b;
        auto& row=out.jacobian[i];
        for(size_t j=0;j<m;++j)row[j]=ng*(row[j]-mean[i]*mean[j])/b;
        if(model.req.ionized)row[charge_index]=ng*(row[charge_index]-mean[i]*mean_charge)/b;
    }
    if(model.req.volume_m3) {
        // n_g = V*p0/(R*T) * sum(exp(A*lambda-g0/RT)).
        // Work in logarithms to avoid overflowing the dimensional product.
        out.residual[m]=x[m]-logz-(std::log(*model.req.volume_m3)+std::log(standard_pressure)-std::log(gas_constant)-std::log(model.req.temperature_K));
        for(size_t i=0;i<m;++i)out.jacobian[m][i]=-mean[i];
        out.jacobian[m][m]=1;
    } else {
        out.residual[m] = logz - (std::log(model.req.pressure_Pa) - std::log(standard_pressure));
        if(model.fixed_gas_moles>0) {
            const double total=ng+model.fixed_gas_moles;
            if(!std::isfinite(total))throw std::runtime_error("Gas amount outside numerical range");
            out.residual[m]-=std::log(ng)-std::log(total);
            out.jacobian[m][m]=-model.fixed_gas_moles/total;
        }
        for (size_t i = 0; i < m; ++i) out.jacobian[m][i] = mean[i];
    }
    if(model.req.ionized) {
        out.jacobian[m][charge_index]=model.req.volume_m3?-mean_charge:mean_charge;
        // Absolute charge groups include fixed particles. Work in logarithms
        // so tiny plasma concentrations do not disappear behind neutral gas.
        double posmax=model.fixed_positive_charge>0?std::log(model.fixed_positive_charge):-std::numeric_limits<double>::infinity();
        double negmax=model.fixed_negative_charge>0?std::log(model.fixed_negative_charge):-std::numeric_limits<double>::infinity();
        for(size_t s=0;s<logweights.size();++s) {
            checkpoint(model.req.budget);
            const int z=model.gases[s]->charge;
            if(z>0)posmax=std::max(posmax,x[m]+logweights[s]-logz+std::log(static_cast<double>(z)));
            if(z<0)negmax=std::max(negmax,x[m]+logweights[s]-logz+std::log(-static_cast<double>(z)));
        }
        if(!std::isfinite(posmax)||!std::isfinite(negmax))throw std::runtime_error("Ionized model needs both positive and negative charge carriers");
        double positive=model.fixed_positive_charge>0?std::exp(std::log(model.fixed_positive_charge)-posmax):0;
        double negative=model.fixed_negative_charge>0?std::exp(std::log(model.fixed_negative_charge)-negmax):0;
        double pos_free=0,neg_free=0; Vector pos_atoms(m,0),neg_atoms(m,0); double pos_charge=0,neg_charge=0;
        for(size_t s=0;s<logweights.size();++s) {
            checkpoint(model.req.budget);
            const int z=model.gases[s]->charge;if(!z)continue;
            const bool pos=z>0;
            const double w=std::exp(x[m]+logweights[s]-logz+std::log(std::abs(static_cast<double>(z)))-(pos?posmax:negmax));
            double& total=pos?positive:negative; auto& atoms=pos?pos_atoms:neg_atoms; double& charge=pos?pos_charge:neg_charge;
            total+=w; (pos?pos_free:neg_free)+=w;charge+=w*(z-mean_charge);
            for(size_t i=0;i<m;++i)atoms[i]+=w*(model.gases[s]->atoms[model.active_elements[i]]-mean[i]);
        }
        if(!(positive>0&&negative>0))throw std::runtime_error("Charge balance outside numerical range");
        out.residual[charge_index]=posmax+std::log(positive)-negmax-std::log(negative);
        for(size_t i=0;i<m;++i)out.jacobian[charge_index][i]=pos_atoms[i]/positive-neg_atoms[i]/negative;
        out.jacobian[charge_index][m]=pos_free/positive-neg_free/negative;
        out.jacobian[charge_index][charge_index]=pos_charge/positive-neg_charge/negative;
    }
    for (size_t k = 0; k < phases.size(); ++k) {
        checkpoint(model.req.budget);
        const Species& solid = *model.solids[phases[k]];
        double r = model.solid_g[phases[k]];
        for (size_t i = 0; i < m; ++i) {
            r -= solid.atoms[model.active_elements[i]]*x[i];
            out.jacobian[phase_start+k][i] = -solid.atoms[model.active_elements[i]];
        }
        out.residual[phase_start+k] = r;
    }
    std::optional<LogGroup> all;
    const auto center=[&](const PairedPhase& row) {
        center_paired_phase(model,phases,row,logweights,out,all);
    };
    if(projected)for(const auto& row:projected->vapor)center(row);
    if(pair)center(*pair);
    if(exchange) {
        if(exchange->total)center(*exchange->total);
        center(exchange->balance);
    }
    return out;
}

double solid_residual(const Model& model, size_t index, const Vector& x) {
    double r = model.solid_g[index];
    for (size_t i = 0; i < model.active_elements.size(); ++i)
        r -= model.solids[index]->atoms[model.active_elements[i]]*x[i];
    return r;
}

// If the condensed phases consume almost the entire feed, starting with
// a bulk gas can mask the tiny signed balances that determine its amount.
// Try one or two neutral carriers in the space orthogonal to the solids.
// This is only an initial guess. Newton and the final checks use all rows.
bool seed_trace_vapor(const Model& model,const detail::PhaseBalances& rows,Vector& x,
                      std::vector<size_t>* seed_phases) {
    if(seed_phases && rows.vapor.size()!=2)return false;
    if(rows.vapor.size()>2 || !rows.determines_vapor())return false;
    for(const auto& row:rows.vapor)if(std::abs(row.target)>1e-10*model.scale)return false;
    const auto& a=rows.vapor.front();
    const auto m=model.active_elements.size();
    const double lp=std::log(model.req.pressure_Pa)-std::log(standard_pressure);
    Vector deficit(model.gases.size());
    for(size_t i=0;i<model.gases.size();++i)deficit[i]=lp-gas_log_weight(model,x,i);
    double best=std::numeric_limits<double>::infinity();
    Vector candidate;
    std::optional<size_t> phase;
    const auto consider=[&](double cost,double log_amount,double da,double db,
                            std::optional<size_t> solid={},double amount=0.) {
        if(!(cost<best && std::isfinite(cost) && std::isfinite(da) && std::isfinite(db)))return;
        best=cost;
        candidate=x;
        for(size_t k=0;k<m;++k) {
            candidate[k]+=da*a.direction[k];
            if(rows.vapor.size()==2)candidate[k]+=db*rows.vapor[1].direction[k];
        }
        candidate[m]=log_amount;
        phase=solid;
        if(phase)candidate.push_back(amount/model.scale);
    };
    for(size_t i=0;i<model.gases.size();++i)if(!model.gases[i]->charge) {
        checkpoint(model.req.budget);
        const double ai=a.difference[i];
        if(rows.vapor.size()==1) {
            if(!ai)continue;
            const double n=a.target/ai;
            if(n>0 && std::isfinite(n))consider(n*deficit[i],std::log(n),deficit[i]/ai,0.);
            continue;
        }
        const auto& b=rows.vapor[1];
        const double bi=b.difference[i];
        // After the ordinary gas-only seed has failed, try a gas and a trace condensate.
        // An already active solid has both projected coefficients zero.
        const auto pair=[&](double aj,double bj,double gap,std::optional<size_t> solid={}) {
            checkpoint(model.req.budget);
            const double det=ai*bj-aj*bi;
            if(!det)return;
            const double ni=(a.target*bj-b.target*aj)/det;
            const double nj=(b.target*ai-a.target*bi)/det;
            if(!(ni>0 && nj>0 && std::isfinite(ni+nj)))return;
            // Only gas constituents contribute to the entropy of mixing.
            const double logn=std::log(solid?ni:ni+nj);
            const double di=solid?deficit[i]:deficit[i]+std::log(ni)-logn;
            const double dj=solid?gap:gap+std::log(nj)-logn;
            consider(ni*di+nj*dj,logn,(di*bj-dj*bi)/det,(dj*ai-di*aj)/det,solid,nj);
        };
        if(seed_phases) {
            for(size_t j=0;j<model.solids.size();++j)
                pair(a.solid_difference[j],b.solid_difference[j],solid_residual(model,j,x),j);
        } else {
            for(size_t j=0;j<i;++j)if(!model.gases[j]->charge)
                pair(a.difference[j],b.difference[j],deficit[j]);
        }
    }
    if(candidate.empty())return false;
    x=std::move(candidate);
    if(phase)seed_phases->push_back(*phase);
    if(model.req.ionized)x[m+1]-=.5*evaluate(model,{},x).residual.back();
    return true;
}

// For a two-element gas, subtract the dominant stoichiometric carrier
// symbolically before summing trace species. This avoids evaluating a tiny
// covariance as the difference of two nearly equal O(1) numbers.
LogGroup log_group(const Model& model,const Vector& logweights,const Vector& coefficients,int sign) {
    checkpoint(model.req.budget);
    const size_t count=model.active_elements.size(), dim=count+(model.req.ionized?1:0);
    double maximum=-std::numeric_limits<double>::infinity();
    for(size_t i=0;i<logweights.size();++i) {
        checkpoint(model.req.budget);
        if(sign*coefficients[i]>0)maximum=std::max(maximum,logweights[i]+std::log(std::abs(coefficients[i])));
    }
    if(!std::isfinite(maximum))throw TPNumericalError("Centered balance lacks a finite sign group");
    double sum=0;Vector mean(dim,0);
    for(size_t i=0;i<logweights.size();++i) if(sign*coefficients[i]>0) {
        checkpoint(model.req.budget);
        const double w=std::exp(logweights[i]+std::log(std::abs(coefficients[i]))-maximum);
        sum+=w;
        for(size_t j=0;j<count;++j)mean[j]+=w*model.gases[i]->atoms[model.active_elements[j]];
        if(model.req.ionized)mean[count]+=w*model.gases[i]->charge;
    }
    if(!std::isfinite(sum)||sum<=0)throw TPNumericalError("Centered balance is outside numerical range");
    for(double& v:mean)v/=sum;
    return {maximum+std::log(sum),std::move(mean)};
}
double log_add(double a,double b) {
    if(a==-std::numeric_limits<double>::infinity())return b;
    const double high=std::max(a,b),low=std::min(a,b);
    return high+std::log1p(std::exp(low-high));
}
void center_paired_phase(const Model& model,const std::vector<size_t>& phases,const PairedPhase& pair,
                         const Vector& weights,Evaluation& out,std::optional<LogGroup>& all) {
    // A non-cancelling solid is a Newton unknown. Keep its full balance
    // here and recover a trace amount from the projection at convergence.
    for(size_t i:phases)if(pair.solid_difference[i]!=0)return;
    const auto& active=model.active_elements;
    // With FIX the excess can be the sole term on one side of the
    // equation. Its log sum starts at -infinity before adding the feed.
    const auto side=[&](int sign) {
        if(sign*pair.target<0 && std::none_of(pair.difference.begin(),pair.difference.end(),
                                             [=](double d){return sign*d>0;}))
            return LogGroup{-std::numeric_limits<double>::infinity(),Vector(active.size()+model.req.ionized,0.)};
        return log_group(model,weights,pair.difference,sign);
    };
    auto plus=side(1);
    auto minus=side(-1);
    auto& row=out.jacobian[pair.row];
    std::fill(row.begin(),row.end(),0.0);
    if(pair.target!=0) {
        // The rounded feed can have a real excess comparable to the trace
        // gases. In weight units the constant inventory term is |b| Z / n_g.
        // Add it on the opposite side and differentiate its scale as well.
        auto& group=pair.target>0 ? minus : plus;
        // All projected balances of this iterate have the same gas weights.
        if(!all)all=log_group(model,weights,Vector(weights.size(),1),1);
        const double excess=std::log(std::abs(pair.target))+all->logsum-std::log(out.gas_moles);
        const double total=log_add(group.logsum,excess);
        const double gas=std::exp(group.logsum-total),fixed=std::exp(excess-total);
        for(size_t j=0;j<group.mean.size();++j)group.mean[j]=gas*group.mean[j]+fixed*all->mean[j];
        group.logsum=total;
        row[active.size()]=std::copysign(fixed,pair.target);
    }
    out.residual[pair.row]=plus.logsum-minus.logsum;
    for(size_t j=0;j<active.size();++j)row[j]=plus.mean[j]-minus.mean[j];
    if(model.req.ionized)row[active.size()+1]=plus.mean.back()-minus.mean.back();
}

// When all but one active condensate cancel exactly in the projection,
// recover the remaining amount from the vapor. This also covers a trace
// oxide with two bulk phases, e.g. graphite and calcium chloride.
struct CondensateEstimate {
    size_t index;
    double scaled,uncertainty;
};

std::optional<CondensateEstimate> projected_condensate(
        const Model& model,const std::vector<size_t>& phases,const PairedPhase& pair,
        size_t phase_start,const Vector& x,const Evaluation& state,const PairedPhase* refined=nullptr) {
    if(phases.empty())return std::nullopt;
    size_t k=phases.size();
    double excess=pair.target,magnitude=std::abs(pair.target);
    for(size_t j=0;j<phases.size();++j)if(pair.solid_difference[phases[j]]!=0) {
        if(refined && refined->solid_difference[phases[j]]!=0) {
            // The narrower balance already determined this phase.
            const double term=pair.solid_difference[phases[j]]*x[phase_start+j]*model.scale;
            excess-=term;
            magnitude+=std::abs(term);
            continue;
        }
        if(k!=phases.size())return std::nullopt;
        k=j;
    }
    if(k==phases.size())return std::nullopt;
    const double d=pair.solid_difference[phases[k]];
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        const double term=pair.difference[i]*(state.gas_moles*state.fractions[i]);
        excess-=term;
        magnitude+=std::abs(term);
    }
    // Do not infer the sign of a phase from a cancellation at roundoff.
    const double uncertainty=(2.0+static_cast<double>(model.gases.size()))*std::numeric_limits<double>::epsilon()*magnitude;
    if(std::abs(excess)<=uncertainty)return std::nullopt;
    const double scaled=excess/d/model.scale;
    if(!std::isfinite(scaled) || std::abs(scaled)<std::numeric_limits<double>::min())return std::nullopt;
    return CondensateEstimate{phase_start+k,scaled,uncertainty/std::abs(d)/model.scale};
}

void refine_paired_trace(const Model& model,const std::vector<size_t>& phases,const PairedPhase& pair,
                         size_t phase_start,Vector& x,Evaluation& state,const PairedPhase* refined=nullptr) {
    auto change=projected_condensate(model,phases,pair,phase_start,x,state,refined);
    if(!change)return;
    const auto index=change->index;
    const double scaled=change->scaled;
    const double old=x[index];
    if(std::abs(scaled-old)<=1e-10*std::abs(scaled))return;
    x[index]=scaled;
    auto trial=evaluate(model,phases,x);
    if(max_abs(trial.residual)<1e-11)state=std::move(trial);
    else x[index]=old;
}

struct CenteredEvaluation { Vector residual; Matrix jacobian; Vector logweights; double logz; };
double centered_volume_target(const Model& model,int element) {
    return std::log(model.req.element_moles[element])-std::log(*model.req.volume_m3)-
        std::log(standard_pressure)+std::log(gas_constant)+std::log(model.req.temperature_K);
}

void set_centered_state_equation(const Model& model,const LogGroup& all,CenteredEvaluation& out) {
    if (!model.req.volume_m3) {
        out.residual[0]=all.logsum-(std::log(model.req.pressure_Pa)-std::log(standard_pressure));
        out.jacobian[0]=all.mean;
        return;
    }
    // At fixed V,T, n_s = V*p0/(R*T) * exp(A_s*lambda-g_s).
    // One absolute elemental balance fixes the scale; centered balances
    // determine the relative trace composition without subtracting its carrier.
    const auto element=model.active_elements.front();
    Vector atoms;
    atoms.reserve(model.gases.size());
    for (const auto* species : model.gases) {
        checkpoint(model.req.budget);
        atoms.push_back(species->atoms[element]);
    }
    auto amount=log_group(model,out.logweights,atoms,1);
    out.residual[0]=amount.logsum-centered_volume_target(model,element);
    out.jacobian[0]=std::move(amount.mean);
}
CenteredEvaluation evaluate_centered(const Model& model,const Vector& x,const Vector& difference) {
    const size_t dim=2+(model.req.ionized?1:0), charge_index=3;
    Vector logweights(model.gases.size()),ones(model.gases.size(),1),charges(model.gases.size());
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        logweights[i]=-model.gas_g[i];
        for(size_t j=0;j<2;++j)logweights[i]+=model.gases[i]->atoms[model.active_elements[j]]*x[j];
        if(model.req.ionized)logweights[i]+=model.gases[i]->charge*x[charge_index];
        if(!std::isfinite(logweights[i]))throw TPNumericalError("Centered gas potential is non-finite");
        charges[i]=model.gases[i]->charge;
    }
    const auto all=log_group(model,logweights,ones,1);
    const auto pos=log_group(model,logweights,difference,1),neg=log_group(model,logweights,difference,-1);
    CenteredEvaluation out{Vector(dim),Matrix(dim,Vector(dim)),std::move(logweights),all.logsum};
    set_centered_state_equation(model,all,out);
    out.residual[1]=pos.logsum-neg.logsum;
    for(size_t j=0;j<dim;++j) out.jacobian[1][j]=pos.mean[j]-neg.mean[j];
    if(model.req.ionized) {
        const auto p=log_group(model,out.logweights,charges,1),n=log_group(model,out.logweights,charges,-1);
        out.residual[2]=p.logsum-n.logsum;
        for(size_t j=0;j<dim;++j)out.jacobian[2][j]=p.mean[j]-n.mean[j];
    }
    return out;
}
double centered_difference(const Species& s,size_t first,size_t second,double bfirst,double bsecond) {
    const double a=s.atoms[first],b=s.atoms[second];
    const double p=a*bsecond,q=b*bfirst;
    if(!std::isfinite(p)||!std::isfinite(q))throw TPNumericalError("Centered composition overflow");
    // At very small scales the error-free FMA product remainder itself may
    // underflow. Refuse rather than infer a sign from an incomplete product.
    const double safe_product=std::numeric_limits<double>::min()/std::numeric_limits<double>::epsilon();
    if((a>0 && bsecond>0 && p<safe_product) || (b>0 && bfirst>0 && q<safe_product))
        throw TPNumericalError("Centered composition product is too small for reliable sign");
    const double pe=std::fma(a,bsecond,-p),qe=std::fma(b,bfirst,-q);
    if(p==q && pe==qe)return 0; // Exact equality of the two product expansions.
    const double first_difference=std::fma(a,bsecond,-q);
    const double d=first_difference-qe;
    const auto ulp=[](double v) {
        return std::abs(std::nextafter(v,std::numeric_limits<double>::infinity())-v);
    };
    const double uncertainty=ulp(first_difference)+ulp(qe);
    if(!std::isfinite(d) || d==0 || std::abs(d)<std::numeric_limits<double>::min() || std::abs(d)<=uncertainty)
        throw TPNumericalError("Centered composition sign is not representable reliably");
    return d;
}
Vector centered_pair_difference(const Model& model) {
    const auto first=static_cast<size_t>(model.active_elements[0]),second=static_cast<size_t>(model.active_elements[1]);
    const double bfirst=model.req.element_moles[first],bsecond=model.req.element_moles[second];
    Vector difference;difference.reserve(model.gases.size());
    for(const auto* s:model.gases) {
        checkpoint(model.req.budget);
        difference.push_back(centered_difference(*s,first,second,bfirst,bsecond));
    }
    return difference;
}
void verify_salt_traces(const Model&,const Result&);
std::optional<HalideExchange> halide_exchange(const Model&,bool reverse=false);
void verify_centered_balances(const Model& model,const Result& result,
                              const std::optional<PairedPhase>& pair=std::nullopt,
                              const detail::PhaseBalances* balances=nullptr,
                              const detail::PhaseBalances* elemental=nullptr) {
    const size_t count=model.gases.size()+model.solids.size();
    if(result.amounts.size()<count)throw std::runtime_error("Missing free species in centered balance");
    if(model.active_elements.size()>=4 && model.solids.size()>=2 && (model.req.fixed_species.empty() || balances)) {
        size_t active=0;
        for(size_t i=model.gases.size();i<count;++i) {
            checkpoint(model.req.budget);
            if(result.amounts[i].moles>0 && ++active==2) {
                verify_salt_traces(model,result);
                break;
            }
        }
    }
    const auto verify_projection=[&](const PairedPhase& projection) {
        // Verify the projected balance on the actual returned quantities,
        // including any non-cancelling active solid (e.g. a nitride).
        double pos=-std::numeric_limits<double>::infinity(),neg=pos;
        if(projection.target!=0)(projection.target>0 ? neg : pos)=std::log(std::abs(projection.target));
        for(size_t i=0;i<count;++i) {
            checkpoint(model.req.budget);
            const double n=result.amounts[i].moles;
            const double d=i<model.gases.size() ? projection.difference[i] : projection.solid_difference[i-model.gases.size()];
            if(n==0 || d==0)continue;
            auto& sum=d>0 ? pos : neg;
            sum=log_add(sum,std::log(n)+std::log(std::abs(d)));
        }
        if(!std::isfinite(pos) || !std::isfinite(neg) || std::abs(pos-neg)>1e-8)
            throw TPNumericalError("Paired phase trace balance failed verification");
    };
    for(const auto* rows:{balances,elemental})if(rows) {
        for(const auto& row:rows->vapor)verify_projection(row);
        for(const auto& row:rows->condensed)verify_projection(row);
    }
    if(pair)verify_projection(*pair);
    if(auto exchange=halide_exchange(model)) {
        verify_projection(exchange->balance);
        if(exchange->total)verify_projection(*exchange->total);
    }
    for(size_t e=0;e<element_count;++e) if(model.req.element_moles[e]>0)
    for(size_t f=e+1;f<element_count;++f) if(model.req.element_moles[f]>0) {
        double pos=-std::numeric_limits<double>::infinity(),neg=pos;
        for(size_t i=0;i<count;++i) {
            checkpoint(model.req.budget);
            const auto& amount=result.amounts[i];
            if(amount.moles==0)continue; // Inactive pure phases are constrained to zero.
            if(!std::isfinite(amount.moles) || amount.moles<std::numeric_limits<double>::min())
                throw std::runtime_error("Centered balance has unrepresentable species amount");
            const Species& s=i<model.gases.size()?*model.gases[i]:*model.solids[i-model.gases.size()];
            const double d=centered_difference(s,e,f,model.req.element_moles[e],model.req.element_moles[f]);
            if(d==0)continue;
            const double term=std::log(amount.moles)+std::log(std::abs(d));
            if(!std::isfinite(term))throw std::runtime_error("Centered balance term is unrepresentable");
            if(d>0)pos=log_add(pos,term);else neg=log_add(neg,term);
        }
        if(!std::isfinite(pos) && !std::isfinite(neg))continue; // Exact identity.
        if(!std::isfinite(pos) || !std::isfinite(neg) || std::abs(pos-neg)>1e-8) {
            std::ostringstream error;error<<"Centered element balance failed verification for "<<element_symbols[e]<<"/"<<element_symbols[f]<<" (log residual "<<(pos-neg)<<")";
            throw TPNumericalError(error.str());
        }
    }
}
double solve_centered_pair(const Model& model,Vector& x,unsigned& iterations,unsigned limit) {
    const auto first=static_cast<size_t>(model.active_elements[0]);
    const double bfirst=model.req.element_moles[first];
    const auto difference=centered_pair_difference(model);
    const size_t dim=2+(model.req.ionized?1:0);
    while(iterations<limit) {
        checkpoint(model.req.budget);
        ++iterations;
        const auto state=evaluate_centered(model,x,difference);
        const double norm=max_abs(state.residual);
        if(norm<1e-11) {
            double mean_first=0;
            for(size_t i=0;i<model.gases.size();++i)
                mean_first+=std::exp(state.logweights[i]-state.logz)*model.gases[i]->atoms[first];
            if(!std::isfinite(mean_first)||mean_first<=0)throw TPNumericalError("Centered gas amount is unrepresentable");
            x[2]=std::log(bfirst)-std::log(mean_first);
            if(!std::isfinite(x[2]))throw TPNumericalError("Centered gas amount is unrepresentable");
            return norm;
        }
        Vector rhs=state.residual;for(double& v:rhs)v=-v;
        Vector step;
        try {step=linear_solve(state.jacobian,rhs,model.req.budget);}
        catch(const std::runtime_error& e) {throw TPNumericalError(std::string("Centered gas: ")+e.what());}
        const double max_step=max_abs(step);
        double alpha=max_step>2?2/max_step:1;
        if(!std::isfinite(alpha)||alpha<=0)throw TPNumericalError("Centered gas step is unrepresentable");
        bool accepted=false;
        for(unsigned backtrack=0;backtrack<=20 && alpha>0;++backtrack,alpha*=.5) {
            checkpoint(model.req.budget);
            Vector trial=x;
            for(size_t j=0;j<dim;++j)trial[j<2?j:3]+=alpha*step[j];
            try {
                if(max_abs(evaluate_centered(model,trial,difference).residual)<norm*(1-1e-4*alpha)) {
                    x=std::move(trial);accepted=true;break;
                }
            } catch(const TPNumericalError&) {}
        }
        if(!accepted)throw TPNumericalError("Centered gas iteration failed to decrease residual");
    }
    throw TPNumericalError("Centered gas iteration limit reached");
}

// A pure carbon phase fixes the carbon potential. Fold that term into each
// gas weight, retaining every gas and its charge. The remaining two elements
// can then be balanced without subtracting nearly equal bulk amounts of steam.
// The full system must still accept the recovered solid amount and potentials.
void seed_saturated_pair(const Model& model,Vector& x,unsigned& iterations,unsigned limit) {
    const auto carbon=*element_index("C");
    const auto column=std::find(model.active_elements.begin(),model.active_elements.end(),carbon)
        -model.active_elements.begin();
    Model vapor=model;
    vapor.active_elements.erase(vapor.active_elements.begin()+column);
    for(size_t i=0;i<vapor.gases.size();++i) {
        checkpoint(model.req.budget);
        vapor.gas_g[i]-=vapor.gases[i]->atoms[carbon]*model.solid_g.front();
    }
    Vector trial(x.begin(),x.end()-1);
    trial.erase(trial.begin()+column);
    try { solve_centered_pair(vapor,trial,iterations,limit); }
    catch(const TPNumericalError&) {return;}
    trial.insert(trial.begin()+column,model.solid_g.front());
    const auto gas=evaluate(model,{},trial);
    const double condensed=-gas.residual[column]*model.req.element_moles[carbon]/model.scale;
    if(!std::isfinite(condensed))return;
    trial.push_back(condensed);
    x=std::move(trial);
}

using detail::exact_centered_determinant;
struct BinaryPhase { const Species* phase; size_t first,second; };
std::optional<BinaryPhase> binary_phase(const std::vector<int>& active,const Species* species) {
    size_t first=active.size(),second=active.size();
    for(size_t j=0;j<active.size();++j)if(species->atoms[active[j]]>0) {
        if(first==active.size())first=j;
        else if(second==active.size())second=j;
        else return std::nullopt;
    }
    if(second==active.size())return std::nullopt;
    return BinaryPhase{species,first,second};
}

const std::array<size_t,4>& halide_elements() {
    static const std::array<size_t,4> halogens{
        *element_index("F"),*element_index("Cl"),*element_index("Br"),*element_index("I")};
    return halogens;
}
bool has_halogen(const ElementVector& feed) {
    const auto& halogens=halide_elements();
    return std::any_of(halogens.begin(),halogens.end(),[&](size_t e){return feed[e]>0;});
}

std::optional<size_t> exchange_halogen(const ElementVector& feed) {
    const auto& halogens=halide_elements();
    std::optional<size_t> index;
    for(const auto e:halogens)if(feed[e]>0) {
        if(index)return {};
        index=e;
    }
    return index;
}

// With two salts, exchange reactions can carry nearly the whole deficit
// in each separate salt balance. Sum the valence-weighted metal rows
// before subtracting *all* halogens, then add the steam or CO2 balance.
std::optional<HalideExchange> mixed_exchange(const Model& model,const std::vector<int>& coupled,
                                             double carbon,bool reverse) {
    const auto& feed=model.req.element_moles;
    const auto& active=model.active_elements;
    const auto o=*element_index("O"),h=*element_index("H"),c=*element_index("C");
    const auto& halogens=halide_elements();
    std::vector<size_t> metals,anions;
    for(int e:coupled) {
        if(e==o || e==h || e==c)continue;
        if(std::find(halogens.begin(),halogens.end(),e)!=halogens.end())anions.push_back(e);
        else metals.push_back(e);
    }
    if(metals.size()!=2 || anions.empty() || anions.size()>2 || model.gases.empty())return {};
    const auto ma=metals[0],mb=metals[1];
    // A metal can have several valences. Match the stoichiometry to
    // the whole feed, retaining the low part of a shared halogen total.
    const auto salts=[&](size_t m,size_t x) {
        std::vector<const Species*> matches;
        for(const auto* phase:model.solids) {
            checkpoint(model.req.budget);
            if(phase->atoms[m]==1 && phase->atoms[x]>0 && binary_phase(active,phase) &&
               (anions.size()==1 || centered_difference(*phase,m,x,feed[m],feed[x])==0))
                matches.push_back(phase);
        }
        return matches;
    };
    auto xa=anions.front(),xb=anions.back();
    auto first=salts(ma,xa),second=salts(mb,xb);
    if(xa!=xb && (first.empty() || second.empty())) {
        std::swap(xa,xb);
        first=salts(ma,xa);
        second=salts(mb,xb);
    }
    const Species *left=nullptr,*right=nullptr;
    using Row=std::array<double,3>;
    double target=std::numeric_limits<double>::infinity();
    for(auto* a:first)for(auto* b:second) {
        checkpoint(model.req.budget);
        const double delta=xa!=xb?0.:-exact_centered_determinant(
            Row{1.,0.,a->atoms[xa]},Row{0.,1.,b->atoms[xb]},Row{feed[ma],feed[mb],feed[xa]});
        if(std::abs(delta)<std::abs(target)) {
            target=delta;
            left=a;
            right=b;
        }
    }
    if(!left || std::abs(target)>8*std::numeric_limits<double>::epsilon()*feed[xa])return {};
    const auto za=left->atoms[xa],zb=right->atoms[xb];
    // With different halogens retain one independent binary balance.
    // Replace the other halogen row by the total, and oxygen by the
    // exchange balance. A shared halogen needs only the latter two.
    const auto position=[&](size_t e){return static_cast<size_t>(std::find(active.begin(),active.end(),e)-active.begin());};
    PairedPhase total{position(reverse?xb:xa),target,{},{}},exchange{position(o),target,{},{}};
    const auto project=[&](const ElementVector& a,Vector& sum,Vector& combined) {
        const double ds=za*a[ma]+zb*a[mb]-a[xa]-(xa==xb?0.:a[xb]);
        sum.push_back(ds);
        combined.push_back(ds+a[h]+carbon*a[c]-2*a[o]);
    };
    for(int e:active) {
        ElementVector unit{};
        unit[e]=1;
        project(unit,total.direction,exchange.direction);
    }
    for(const auto* row:model.gases) {
        checkpoint(model.req.budget);
        project(row->atoms,total.difference,exchange.difference);
    }
    for(const auto* row:model.solids) {
        checkpoint(model.req.budget);
        project(row->atoms,total.solid_difference,exchange.solid_difference);
    }
    for(const auto* projection:{&total,&exchange}) {
        const auto& d=projection->difference;
        if(*std::min_element(d.begin(),d.end())>=0 || *std::max_element(d.begin(),d.end())<=0)return {};
    }
    return HalideExchange{xa==xb?nullptr:(reverse?left:right),std::move(exchange),std::move(total),{left,right}};
}

// In steam, CO2 or CO the same trace products can dominate two balances.
// Add H - 2 O, 4 C - 2 O or 2 C - 2 O to z M - X (X is the halogen).
// This cancels the stoichiometric carriers and, for example, hydroxides
// in steam or carbonates in CO2. Neither products nor amounts are fixed.
std::optional<HalideExchange> halide_exchange(const Model& model,bool reverse) {
    const auto& feed=model.req.element_moles;
    const auto o=*element_index("O"),h=*element_index("H"),c=*element_index("C");
    const auto& active=model.active_elements;
    if(active.size()<4 || model.fixed_positive_charge || model.fixed_negative_charge || !feed[o])return {};
    if(!has_halogen(feed))return {};
    const bool water=feed[h]>0 && feed[c]==0 && feed[h]==2*feed[o];
    const double carbon=2*feed[c]==feed[o] ? 4. : feed[c]==feed[o] ? 2. : 0.;
    if(!water && !(carbon>0 && feed[h]==0))return {};
    const auto oxygen=std::find(active.begin(),active.end(),static_cast<int>(o));
    if(oxygen==active.end())return {};
    const auto coupled=detail::coupled_phase_elements(model.req,active,
        {model.gases,model.gas_g},{model.solids,model.solid_g});
    if(coupled.size()==5 || coupled.size()==6) {
        const auto carrier=water?h:c;
        if(std::find(coupled.begin(),coupled.end(),carrier)==coupled.end())return {};
        return mixed_exchange(model,coupled,carbon,reverse);
    }
    if(coupled.size()!=4)return {};
    const auto halogen=exchange_halogen(feed);
    if(!halogen)return {};
    const auto x=*halogen;
    for(int e:coupled) {
        if(e==x || e==o || e==h || e==c)continue;
        const auto find_salt=[&](const auto& species)->const Species* {
            for(const auto* phase:species) {
                checkpoint(model.req.budget);
                const auto& a=phase->atoms;
                if(!phase->charge && a[e]==1 && a[x] && binary_phase(active,phase) &&
                   centered_difference(*phase,e,x,feed[e],feed[x])==0)return phase;
            }
            return nullptr;
        };
        // FIX and DEL can both remove the condensed salt. A neutral
        // gas of the same stoichiometry defines the same balance. Use
        // only free candidates and the inventory left after FIX.
        auto* phase=find_salt(model.solids);
        if(!phase)phase=find_salt(model.gases);
        if(phase) {
            const auto& a=phase->atoms;
            PairedPhase row{static_cast<size_t>(oxygen-active.begin()),0,{},{}};
            const auto coefficient=[&](const Species& s) {
                return a[x]*s.atoms[e]-s.atoms[x]+(water?s.atoms[h]:carbon*s.atoms[c])-2*s.atoms[o];
            };
            bool pos=false,neg=false;
            for(const auto* gas:model.gases) {
                checkpoint(model.req.budget);
                const double d=coefficient(*gas);
                row.difference.push_back(d);
                pos|=d>0;
                neg|=d<0;
            }
            if(!pos || !neg)return {};
            for(const auto* solid:model.solids) {
                checkpoint(model.req.budget);
                row.solid_difference.push_back(coefficient(*solid));
            }
            return HalideExchange{phase,std::move(row),{}};
        }
    }
    return {};
}

// In a mixture of two salts, exchange products can dominate both
// binary balances. Cancel the largest such contribution as well, e.g.
// Cl - K and F - Na alone can hide a discrepancy in Cl + F - K - Na.
void verify_salt_traces(const Model& model,const Result& result) {
    const auto coupled=detail::coupled_phase_elements(model.req,model.active_elements,
        {model.gases,model.gas_g},{model.solids,model.solid_g});
    if(coupled.size()!=4)return;
    std::vector<BinaryPhase> pairs;
    const auto& feed=model.req.element_moles;
    for(const auto* phase:model.solids) {
        checkpoint(model.req.budget);
        const auto pair=binary_phase(coupled,phase);
        if(!pair)continue;
        const int i=coupled[pair->first],j=coupled[pair->second];
        // Only exact feed ratios cancel here. A real excess, however
        // small, stays in the full signed balances of the phase search.
        if(centered_difference(*phase,i,j,feed[i],feed[j])!=0)continue;
        if(std::none_of(pairs.begin(),pairs.end(),[&](const BinaryPhase& p){
            return p.first==pair->first && p.second==pair->second;
        }))pairs.push_back(*pair);
    }
    for(const auto& a:pairs)for(const auto& b:pairs) {
        checkpoint(model.req.budget);
        if(a.first>=b.first || a.second==b.first || a.second==b.second)continue;
        const auto difference=[&](const BinaryPhase& p,const Species& s){
            const int i=coupled[p.first],j=coupled[p.second];
            return centered_difference(s,i,j,p.phase->atoms[i],p.phase->atoms[j]);
        };
        using Row=std::array<double,3>;
        std::vector<Row> rows;
        rows.reserve(model.gases.size()+model.solids.size());
        double largest=0;
        Row anchor{};
        for(size_t i=0;i<model.gases.size()+model.solids.size();++i) {
            checkpoint(model.req.budget);
            const auto& s=i<model.gases.size()?*model.gases[i]:*model.solids[i-model.gases.size()];
            const Row row{difference(a,s),difference(b,s),0};
            rows.push_back(row);
            if((row[0]!=0 || row[1]!=0) && result.amounts[i].moles>largest) {
                anchor=row;
                largest=result.amounts[i].moles;
            }
        }
        if(anchor[0]==0 || anchor[1]==0)continue;
        double positive=-std::numeric_limits<double>::infinity(),negative=positive;
        for(size_t i=0;i<rows.size();++i) {
            checkpoint(model.req.budget);
            if(result.amounts[i].moles==0)continue;
            const double d=exact_centered_determinant(rows[i],anchor,Row{0,0,1});
            if(d==0)continue;
            auto& sum=d>0?positive:negative;
            sum=log_add(sum,std::log(result.amounts[i].moles)+std::log(std::abs(d)));
        }
        if(positive==negative && positive==-std::numeric_limits<double>::infinity())continue;
        if(!(std::abs(positive-negative)<=1e-8))
            throw TPNumericalError("Salt vapor trace balance failed verification");
    }
}
enum class PairMode { standard, vapor_projection, fixed_vapor, fixed_compound, one_sided, boundary };

std::optional<PairedPhase> paired_phase(const Model& model,const ElementVector& feed,
                                        PairMode mode=PairMode::standard,const Species* salt=nullptr,
                                        const Species* fixed_ion=nullptr) {
    const bool vapor_projection=mode==PairMode::vapor_projection;
    const bool molecule=mode==PairMode::fixed_compound;
    const bool boundary=mode==PairMode::boundary;
    const bool one_sided=mode==PairMode::one_sided || boundary;
    const bool fixed_vapor=mode==PairMode::fixed_vapor || one_sided || molecule;
    if(!fixed_vapor && !model.req.fixed_species.empty() && !fixed_ion &&
       (model.fixed_positive_charge || model.fixed_negative_charge ||
        !feed[*element_index("O")] || !exchange_halogen(feed)))return std::nullopt;
    const auto& active=model.active_elements;
    const auto project=[&](size_t row,double target,double scale,auto difference)->std::optional<PairedPhase> {
        if(mode==PairMode::one_sided && target!=0)return std::nullopt;
        // Use the ordinary projections only near stoichiometry. For a
        // prescribed compound we know which terms cancel in the vapor.
        const bool binary_excess=target!=0 && active.size()==2 && model.solids.size()==1 && !model.req.volume_m3;
        // In the mixed-gas retry, even a small prescribed amount
        // changes the free feed ratio. Keep this excess in the gas
        // equation when the salt itself cancels from the balance.
        const double threshold=fixed_vapor && !boundary ? 1e-3 :
            binary_excess ? 1e-8 : 8*std::numeric_limits<double>::epsilon();
        if(!molecule && std::abs(target)>threshold*scale)return std::nullopt;
        PairedPhase result{row,target,{},{}};
        // The known feed excess itself supplies one sign if FIX
        // removes all free carriers on the other side of a salt.
        bool positive=fixed_vapor && target<0,negative=fixed_vapor && target>0,paired=false;
        for(const auto* gas:model.gases) {
            checkpoint(model.req.budget);
            const double d=difference(*gas);
            result.difference.push_back(d);
            positive|=d>0;
            negative|=d<0;
            paired|=d==0 && gas->atoms[active[row]]>0;
        }
        if(one_sided) {
            if(boundary) {
                if(positive && negative)return std::nullopt;
            } else if(!paired || positive==negative)return std::nullopt;
        } else if(!positive || !negative || (!paired && (molecule || (!binary_excess && !salt))))return std::nullopt;
        for(const auto* phase:model.solids) {
            checkpoint(model.req.budget);
            const double d=difference(*phase);
            result.solid_difference.push_back(d);
            if(boundary) {
                positive|=d>0;
                negative|=d<0;
            }
        }
        if(boundary && positive==negative)return std::nullopt;
        if(boundary && target!=0) {
            // The signed target contributes the opposite sign above.
            // If all coefficients are zero or point the wrong way, no
            // nonnegative combination can satisfy this elemental balance.
            Species unit{};
            unit.atoms[active[row]]=1;
            const double weight=difference(unit);
            if(weight==0)return std::nullopt;
            const double excess=target/weight;
            if(!std::isfinite(excess) || excess==0)return std::nullopt;
            std::ostringstream error;
            error.imbue(std::locale::classic());
            error<<"Баланс элементов невозможен. "
                 <<(excess>0 ? "Избыток " : "Недостаток ")<<element_symbols[active[row]]
                 <<" относительно ";
            bool first=true;
            for(std::size_t k=0;k<active.size();++k)if(k!=row) {
                unit.atoms={};
                unit.atoms[active[k]]=1;
                if(difference(unit)==0)continue;
                if(!first)error<<" и ";
                error<<element_symbols[active[k]];
                first=false;
            }
            error<<" после пересчёта состава составляет "<<std::setprecision(8)<<std::abs(excess)
                 <<" моль. Доступные вещества не могут компенсировать эту разность.";
            throw std::runtime_error(error.str());
        }
        return result;
    };
    const auto project_binary=[&](const BinaryPhase& positions)->std::optional<PairedPhase> {
        const auto* phase=positions.phase;
        const int a=active[positions.first],b=active[positions.second];
        const double target=-centered_difference(*phase,a,b,feed[a],feed[b]);
        // Verify a saturated vapor on the full feed when one charged gas
        // has been fixed. This cancels that gas before summing traces.
        const double shift=fixed_ion ? centered_difference(*fixed_ion,a,b,phase->atoms[a],phase->atoms[b])/fixed_ion->charge : 0.;
        if(fixed_ion && (target!=0 || shift==0))return std::nullopt;
        auto result=project(positions.second,target,phase->atoms[b]*feed[a],[&](const Species& s){
            return centered_difference(s,a,b,phase->atoms[a],phase->atoms[b])-s.charge*shift;
        });
        if(result && fixed_vapor && salt) {
            result->direction.assign(active.size(),0.);
            result->direction[positions.first]=phase->atoms[b];
            result->direction[positions.second]=-phase->atoms[a];
        }
        return result;
    };
    if(salt) {
        const auto entry=binary_phase(active,salt);
        return entry ? project_binary(*entry) : std::nullopt;
    }
    std::vector<BinaryPhase> binary;
    for(const auto* phase:model.solids) {
        checkpoint(model.req.budget);
        const auto entry=binary_phase(active,phase);
        if(!entry)continue;
        binary.push_back(*entry);
        if(vapor_projection)continue;
        if(auto pair=project_binary(*entry))return pair;
    }
    if(boundary) {
        // A stoichiometric gas can be the only carrier of the other
        // element, including in an entirely gaseous table.
        for(const auto* gas:model.gases) {
            checkpoint(model.req.budget);
            const auto entry=binary_phase(active,gas);
            if(!entry)continue;
            if(auto pair=project_binary(*entry))return pair;
            binary.push_back(*entry);
        }
    }
    if(fixed_ion || binary.empty())return std::nullopt;
    const auto anchor_count=binary.size();
    if(vapor_projection) {
        // A carbonate can split into an oxide and CO2. Cancel both bulk
        // carriers so the remaining oxygen balance is evaluated on traces.
        for(const auto* gas:model.gases) {
            checkpoint(model.req.budget);
            if(gas->charge)continue;
            if(auto entry=binary_phase(active,gas))binary.push_back(*entry);
        }
    }
    // Two phases may share an element, e.g. Cl = 2 Mg + 2 Ca. Replace only
    // the shared element row. The determinant cancels both phases exactly
    // and preserves the sign of any small excess in the input inventory.
    for(size_t i=vapor_projection?anchor_count:0;i<binary.size();++i)for(size_t j=0;j<std::min(i,anchor_count);++j) {
        checkpoint(model.req.budget);
        const auto& left=binary[i];
        const auto& right=binary[j];
        const size_t common=left.first==right.first || left.first==right.second ? left.first : left.second;
        if(common!=right.first && common!=right.second)continue;
        const int a=active[common],b=active[common==left.first ? left.second : left.first],
                  c=active[common==right.first ? right.second : right.first];
        if(b==c)continue;
        const auto subset=[=](const ElementVector& atoms){return Vector{atoms[a],atoms[b],atoms[c]};};
        const auto u=subset(left.phase->atoms),v=subset(right.phase->atoms);
        const double target=exact_centered_determinant(u,v,subset(feed));
        if(auto pair=project(common,target,u[1]*v[2]*feed[a],[&](const Species& s){
            return exact_centered_determinant(u,v,subset(s.atoms));
        }))return pair;
    }
    return std::nullopt;
}

struct ThreeBalances {Vector first,second;};
ThreeBalances centered_three_balances(const Model& model,const Species& anchor) {
    Vector b(3),a(3);for(size_t i=0;i<3;++i){b[i]=model.req.element_moles[model.active_elements[i]];a[i]=anchor.atoms[model.active_elements[i]];}
    size_t pi=0,pj=0;double largest=0;
    for(size_t i=0;i<3;++i)for(size_t j=i+1;j<3;++j) {
        const double d=centered_difference(anchor,model.active_elements[i],model.active_elements[j],b[i],b[j]);
        if(std::abs(d)>largest){largest=std::abs(d);pi=i;pj=j;}
    }
    if(largest==0)throw TPNumericalError("Centered anchor is proportional to inventory");
    ThreeBalances out;
    const auto append=[&](const Species* s) {
        checkpoint(model.req.budget);
        out.first.push_back(centered_difference(*s,model.active_elements[pi],model.active_elements[pj],b[pi],b[pj]));
        Vector v(3);for(size_t i=0;i<3;++i)v[i]=s->atoms[model.active_elements[i]];
        out.second.push_back(exact_centered_determinant(b,a,v));
    };
    for(const auto* s:model.gases)append(s);for(const auto* s:model.solids)append(s);
    return out;
}
void verify_centered_three_balances(const Model& model,const Result& result) {
    if(model.active_elements.size()!=3)throw TPNumericalError("Invalid ternary balance dimensions");
    // Pairwise balances can all be dominated by two abundant carriers while
    // the remaining trace direction is wrong. Use the actual final amounts.
    const size_t count=model.gases.size()+model.solids.size();
    std::vector<size_t> order(count);for(size_t i=0;i<count;++i)order[i]=i;
    std::sort(order.begin(),order.end(),[&](size_t a,size_t b){checkpoint(model.req.budget);return result.amounts[a].moles>result.amounts[b].moles;});
    const auto add=[](double old,double value){if(!std::isfinite(old))return value;const double hi=std::max(old,value),lo=std::min(old,value);return hi+std::log1p(std::exp(lo-hi));};
    bool verified=false;
    for(size_t anchor:order) {
        checkpoint(model.req.budget);
        if(result.amounts[anchor].moles==0)continue;
        ThreeBalances balances;
        try {balances=centered_three_balances(model,anchor<model.gases.size()?*model.gases[anchor]:*model.solids[anchor-model.gases.size()]);}
        catch(const TPNumericalError&){continue;}
        bool nontrivial=false;
        for(const auto* coefficients:{&balances.first,&balances.second}) {
            double positive=-std::numeric_limits<double>::infinity(),negative=positive;
            for(size_t i=0;i<count;++i)if(result.amounts[i].moles>0 && (*coefficients)[i]!=0) {
                checkpoint(model.req.budget);
                const double term=std::log(result.amounts[i].moles)+std::log(std::abs((*coefficients)[i]));
                if(!std::isfinite(term))throw TPNumericalError("Centered gas trace balance is unrepresentable");
                if((*coefficients)[i]>0)positive=add(positive,term);else negative=add(negative,term);
            }
            if(!std::isfinite(positive) && !std::isfinite(negative))continue;
            if(!std::isfinite(positive) || !std::isfinite(negative) || std::abs(positive-negative)>1e-8)
                throw TPNumericalError("Centered gas trace balance failed verification");
            if(coefficients==&balances.second)nontrivial=true;
        }
        if(nontrivial){verified=true;break;}
    }
    if(!verified)throw TPNumericalError("Centered three-element trace balance could not be verified");
}
CenteredEvaluation evaluate_centered_three(const Model& model,const Vector& x,const ThreeBalances& balances) {
    Vector weights(model.gases.size()),ones(model.gases.size(),1);
    for(size_t i=0;i<weights.size();++i) {
        checkpoint(model.req.budget);
        weights[i]=-model.gas_g[i];for(size_t j=0;j<3;++j)weights[i]+=model.gases[i]->atoms[model.active_elements[j]]*x[j];
        if(!std::isfinite(weights[i]))throw TPNumericalError("Centered gas potential is non-finite");
    }
    const auto all=log_group(model,weights,ones,1);
    const auto p1=log_group(model,weights,balances.first,1),n1=log_group(model,weights,balances.first,-1);
    const auto p2=log_group(model,weights,balances.second,1),n2=log_group(model,weights,balances.second,-1);
    CenteredEvaluation out{Vector(3),Matrix(3,Vector(3)),std::move(weights),all.logsum};
    out.residual={0,p1.logsum-n1.logsum,p2.logsum-n2.logsum};
    set_centered_state_equation(model,all,out);
    for(size_t j=0;j<3;++j){out.jacobian[1][j]=p1.mean[j]-n1.mean[j];out.jacobian[2][j]=p2.mean[j]-n2.mean[j];}
    return out;
}
double solve_centered_three(const Model& model,Vector& x,const ThreeBalances& balances,unsigned& iterations,unsigned limit) {
    const auto first=static_cast<size_t>(model.active_elements[0]);
    while(iterations<limit) {
        checkpoint(model.req.budget);
        ++iterations;const auto state=evaluate_centered_three(model,x,balances);const double norm=max_abs(state.residual);
        if(norm<1e-11) {
            double mean=0;for(size_t i=0;i<model.gases.size();++i)mean+=std::exp(state.logweights[i]-state.logz)*model.gases[i]->atoms[first];
            if(!std::isfinite(mean)||mean<=0)throw TPNumericalError("Centered gas amount is unrepresentable");
            x[3]=std::log(model.req.element_moles[first])-std::log(mean);
            if(!std::isfinite(x[3]))throw TPNumericalError("Centered gas amount is unrepresentable");
            return norm;
        }
        Vector rhs=state.residual;for(double& v:rhs)v=-v;
        Vector step;try{step=linear_solve(state.jacobian,rhs,model.req.budget);}catch(const std::runtime_error& e){throw TPNumericalError(std::string("Centered gas: ")+e.what());}
        const double largest=max_abs(step);double alpha=largest>2?2/largest:1;bool accepted=false;
        if(!std::isfinite(alpha)||alpha<=0)throw TPNumericalError("Centered gas step is unrepresentable");
        for(unsigned backtrack=0;backtrack<=20 && alpha>0;++backtrack,alpha*=.5) {
            checkpoint(model.req.budget);
            Vector trial=x;for(size_t j=0;j<3;++j)trial[j]+=alpha*step[j];
            try{if(max_abs(evaluate_centered_three(model,trial,balances).residual)<norm*(1-1e-4*alpha)){x=std::move(trial);accepted=true;break;}}
            catch(const TPNumericalError&){}
        }
        if(!accepted)throw TPNumericalError("Centered gas iteration failed to decrease residual");
    }
    throw TPNumericalError("Centered gas iteration limit reached");
}

// For singly charged gases with a nonzero fixed charge, the free gas
// must have mean charge -Q/n. Orient the charge coordinate toward the
// required carriers. With r=|Q|/n and neutral weight C, the balance is
// (1-r) A exp(phi) = (1+r) B exp(-phi) + r C. Solve the positive root
// in log space, even if the free ions are far below the neutral amounts.
bool seed_fixed_charge(const Model& model,Vector& seed) {
    const double charge=model.fixed_positive_charge-model.fixed_negative_charge;
    const double n=std::max(model.scale,2*std::abs(charge));
    if(!std::isfinite(n) || charge==0)return false;
    const double direction=charge<0?1.:-1.;
    const auto& active=model.active_elements;
    const double absent=-std::numeric_limits<double>::infinity();
    double a=absent,b=absent,c=absent;
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        const auto& s=*model.gases[i];
        double weight=-model.gas_g[i];
        for(size_t j=0;j<active.size();++j)weight+=s.atoms[active[j]]*seed[j];
        if(!std::isfinite(weight))return false;
        auto& sum=s.charge==0?c:(direction*s.charge>0?a:b);
        sum=log_add(sum,weight);
    }
    if(a==absent || c==absent)return false;
    const double r=std::abs(charge)/n;
    a+=std::log1p(-r);
    b+=std::log1p(r);
    c+=std::log(std::abs(charge))-std::log(n);
    const double root=log_add(c,.5*log_add(2*c,std::log(4.)+a+b))-std::log(2.)-a;
    if(!std::isfinite(root))return false;
    seed[active.size()]=std::log(n);
    seed.back()=direction*root;
    return true;
}

// Try a saturated set that includes an exchange product. The four
// possible salts have only three independent saturation equations.
std::optional<double> cross_seed(const Model& model,std::vector<size_t>& indices,Vector& x,bool other) {
    const auto& active=model.active_elements;
    const auto& b=model.req.element_moles;
    const auto& g=model.solid_g;
    const auto& rows=model.solids;
    const auto a=indices[0],d=indices[1];
    size_t u=0,v=0,m=0,n=0;
    const auto locate=[&](size_t index,size_t& halogen,size_t& metal) {
        const auto atom=exchange_halogen(rows[index]->atoms);
        if(!atom)return false;
        const auto pair=binary_phase(active,rows[index]);
        if(!pair)return false;
        halogen=active[pair->first]==*atom?pair->first:pair->second;
        metal=halogen==pair->first?pair->second:pair->first;
        return true;
    };
    if(!locate(a,u,m) || !locate(d,v,n) || u==v)return {};
    const auto cross=[&](size_t i,size_t j,double z) {
        ElementVector atoms{};
        atoms[active[i]]=1;
        atoms[active[j]]=z;
        const auto it=std::find_if(rows.begin(),rows.end(),[&](const Species* s){return s->atoms==atoms;});
        return static_cast<size_t>(it-rows.begin());
    };
    const double za=rows[a]->atoms[active[u]],zd=rows[d]->atoms[active[v]];
    const auto av=cross(m,v,za),du=cross(n,u,zd);
    if(av==rows.size() || du==rows.size())return {};
    // Compare Gibbs energies per mole of exchanged halogen. Start
    // with the preferred pair and the excess of the remaining salt.
    // Newton may add or remove any phase during the stability check.
    const auto da=(g[a]-g[av])/za,dd=(g[du]-g[d])/zd;
    const bool swapped=da>dd;
    const bool use_a=swapped ? b[active[u]]>b[active[v]] : other;
    if(swapped)indices={av,du,use_a?a:d};
    else indices.push_back(use_a?av:du);
    const double delta=use_a?da:dd;
    if(x[u]-x[v]>delta)x[u]=x[v]+delta;
    else x[v]=x[u]-delta;
    x[m]=swapped?g[av]-za*x[v]:g[a]-za*x[u];
    x[n]=swapped?g[du]-zd*x[u]:g[d]-zd*x[v];
    return swapped?std::abs(b[active[u]]-b[active[v]])/(use_a?za:zd):0.;
}

// A high halogen potential can suppress every gas carrying H or C.
// Restore a starting pressure for the steam, CO or CO2 on this feed.
// The gas composition and total remain unknowns of the full solve.
void seed_gas_carrier(const Model& model,Vector& seed) {
    const auto& req=model.req;
    const auto& active=model.active_elements;
    const auto h=*element_index("H"),c=*element_index("C"),o=*element_index("O");
    const auto e=req.element_moles[h]>0?h:c;
    const auto pos=std::find(active.begin(),active.end(),e);
    if(pos==active.end())return;
    ElementVector carrier{};
    carrier[e]=e==h?2:1;
    carrier[o]=e==h || req.element_moles[o]==req.element_moles[c]?1:2;
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(req.budget);
        if(model.gases[i]->atoms!=carrier || model.gases[i]->charge)continue;
        const double n=req.element_moles[e]/carrier[e];
        const double scale=req.volume_m3?gas_constant*req.temperature_K / *req.volume_m3 :
            req.pressure_Pa/(n+model.fixed_gas_moles);
        const double weight=std::log(scale*n/standard_pressure);
        if(std::isfinite(weight))seed[pos-active.begin()]+=(weight-gas_log_weight(model,seed,i))/carrier[e];
        return;
    }
}

// Center steep trace gas ratios before varying the salt amounts. Each
// direction leaves both salts, the main gas and the carrier unchanged.
// These short scalar solves supply only the initial potentials.
void center_salt_seed(const Model& model,const HalideExchange& exchange,Vector& x) {
    for(unsigned sweep=0;sweep<3;++sweep)for(const auto* row:{&*exchange.total,&exchange.balance}) {
        for(unsigned iter=0;iter<8;++iter) {
            checkpoint(model.req.budget);
            Vector weights;
            for(size_t i=0;i<model.gases.size();++i)weights.push_back(gas_log_weight(model,x,i));
            const auto upper=log_group(model,weights,row->difference,1);
            const auto lower=log_group(model,weights,row->difference,-1);
            const double error=upper.logsum-lower.logsum;
            if(std::abs(error)<1e-8)break;
            double slope=0;
            for(size_t j=0;j<row->direction.size();++j)
                slope+=(upper.mean[j]-lower.mean[j])*row->direction[j];
            if(!(slope>0))break;
            for(size_t j=0;j<row->direction.size();++j)x[j]-=row->direction[j]*(error/slope);
        }
    }
}

// When FIX removes the sole neutral atom of one element, its free
// inventory can be carried by a cation. Start with one pure gas
// per element and as many electrons as positive charges. A second
// pass can use neutral clusters when no free atom remains (e.g. Bi2).
// All candidates remain in the subsequent equilibrium solve.
enum class AtomicSeed { atoms, clusters, limit_carriers };
std::optional<Vector> atomic_ion_seed(const Model& model,AtomicSeed mode=AtomicSeed::atoms) {
    const auto& active=model.active_elements;
    const auto count=model.gases.size();
    size_t electron=count;
    std::vector<size_t> atoms(active.size(),count);
    for(size_t i=0;i<count;++i) {
        checkpoint(model.req.budget);
        const auto& gas=*model.gases[i];
        if(gas.name=="e-" && gas.charge==-1) {electron=i;continue;}
        if(gas.charge<0 || gas.charge>1)continue;
        for(size_t j=0;j<active.size();++j) {
            const auto e=active[j];
            const double size=gas.atoms[e];
            if(size!=1 && !(mode==AtomicSeed::clusters && !gas.charge && size>1))continue;
            ElementVector pure{};
            pure[e]=size;
            if(gas.atoms!=pure)continue;
            const auto* old=atoms[j]==count ? nullptr : model.gases[atoms[j]];
            if(!old || gas.charge<old->charge || (gas.charge==old->charge && size<old->atoms[e]))atoms[j]=i;
        }
    }
    if(electron==count)return std::nullopt;
    double ng=0,ne=0;
    for(size_t j=0;j<active.size();++j) {
        if(atoms[j]==count)return std::nullopt;
        const auto e=active[j];
        const double n=model.req.element_moles[e]/model.gases[atoms[j]]->atoms[e];
        ng+=n;
        if(model.gases[atoms[j]]->charge==1)ne+=n;
    }
    ng+=ne;
    const double total=ng+model.fixed_gas_moles;
    if(!(ne>0) || !std::isfinite(total))return std::nullopt;
    // a_i = n_i RT/(V P0) at fixed volume. Only the pressure form
    // needs the total gas amount, including the prescribed vapor.
    const double factor=model.req.volume_m3
        ? std::log(gas_constant)+std::log(model.req.temperature_K)-std::log(*model.req.volume_m3)-std::log(standard_pressure)
        : std::log(model.req.pressure_Pa)-std::log(standard_pressure)-std::log(total);
    double charge=-(model.gas_g[electron]+factor+std::log(ne));
    Vector potentials;
    for(size_t j=0;j<active.size();++j) {
        const auto i=atoms[j];
        const auto e=active[j];
        const double size=model.gases[i]->atoms[e];
        potentials.push_back((model.gas_g[i]+factor+std::log(model.req.element_moles[e]/size)-
                              model.gases[i]->charge*charge)/size);
    }
    // A fixed atom can force a cation into the gas. At its electron
    // potential, a neutral cluster or an anion can displace the neutral
    // atom of another element. Bound each by its free atom inventory.
    if(mode==AtomicSeed::limit_carriers) {
        bool limited=false;
        const auto carriers=[&](int sign,const auto& visit) {
            for(size_t i=0;i<count;++i) {
                checkpoint(model.req.budget);
                const auto& gas=*model.gases[i];
                if(gas.charge!=sign)continue;
                for(size_t j=0;j<active.size();++j) {
                    const double size=gas.atoms[active[j]];
                    if(size>0 && !model.gases[atoms[j]]->charge && i!=atoms[j])
                        visit(i,j,size,model.req.element_moles[active[j]]);
                }
            }
        };
        const auto bound=[&](size_t i,size_t j,double size,double available) {
            const double upper=(model.gas_g[i]+factor+std::log(available)-std::log(size)-
                                model.gases[i]->charge*charge)/size;
            if(upper<potentials[j]) { potentials[j]=upper;limited=true; }
        };
        carriers(0,bound);
        // Where anions could outnumber the estimated cations, keep the
        // neutral carrier and limit the anion by the available charge.
        // Set the common electron potential before bounding any anions.
        double adjusted=charge;
        carriers(-1,[&](size_t i,size_t j,double size,double available) {
            if(available/size>ne)
                adjusted=std::max(adjusted,size*potentials[j]-model.gas_g[i]-factor-std::log(ne));
        });
        if(adjusted>charge) {
            for(size_t j=0;j<active.size();++j)
                if(model.gases[atoms[j]]->charge)potentials[j]-=adjusted-charge;
            charge=adjusted;
            limited=true;
        }
        carriers(-1,bound);
        if(!limited)return std::nullopt;
    }
    potentials.push_back(std::log(ng));
    potentials.push_back(charge);
    return potentials;
}

// Start with potentials bounded by each element's pure gases. In one sweep
// reduce them for mixed gases so no species alone would require more than
// the available amount of any constituent. At fixed pressure the gas total
// is only an estimate here. Newton still solves the original equations.
enum class GasSeed { standard, saturated_carbon, retighten, mixed_carrier };
std::optional<Vector> bounded_gas_seed(const Model& model, GasSeed mode=GasSeed::standard,
                                       const std::vector<size_t>& salts={}) {
    const auto& active=model.active_elements;
    const size_t dim=active.size();
    const double scale=model.req.volume_m3
        ? std::log(gas_constant)+std::log(model.req.temperature_K)-std::log(*model.req.volume_m3)
        : std::log(model.req.pressure_Pa)-std::log(model.scale);
    Vector seed(dim,std::numeric_limits<double>::infinity()),bounds(model.gases.size());
    for(size_t i=0;i<model.gases.size();++i) {
        checkpoint(model.req.budget);
        if(model.gases[i]->charge)continue;
        const auto& atoms=model.gases[i]->atoms;
        size_t count=0,last=0;
        double maximum=std::numeric_limits<double>::infinity();
        for(size_t j=0;j<dim;++j)if(atoms[active[j]]>0) {
            ++count;last=j;
            const int e=active[j];
            maximum=std::min(maximum,std::log(model.req.element_moles[e])-std::log(atoms[e]));
        }
        bounds[i]=model.gas_g[i]+maximum+scale-std::log(standard_pressure);
        if(count==1)seed[last]=std::min(seed[last],bounds[i]/atoms[active[last]]);
    }
    const auto constrain=[&](size_t j,double upper) {
        for(size_t i=0;i<model.gases.size();++i) {
            checkpoint(model.req.budget);
            if(model.gases[i]->charge)continue;
            const auto& atoms=model.gases[i]->atoms;
            if(atoms[active[j]]==0)continue;
            double available=bounds[i];
            for(size_t k=0;k<dim;++k)if(k!=j)available-=atoms[active[k]]*seed[k];
            upper=std::min(upper,available/atoms[active[j]]);
        }
        return upper;
    };
    if(mode==GasSeed::mixed_carrier) {
        // FIX or DEL can remove the only pure neutral gas for an element.
        // Bound its potential from a molecule such as KCl or K2Cl2
        // using finite pure-vapor bounds for the other elements.
        // Adjust the least abundant elements first so an independent
        // gas such as argon does not affect the order for the salt.
        if(dim<2)return std::nullopt;
        const auto& amounts=model.req.element_moles;
        std::vector<size_t> order;
        for(size_t j=0;j<dim;++j)order.push_back(j);
        std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){
            if(std::isfinite(seed[a])!=std::isfinite(seed[b]))return !std::isfinite(seed[a]);
            return amounts[active[a]]<amounts[active[b]];
        });
        if(!std::isfinite(seed[order[1]]))return std::nullopt;
        for(const auto j:order) {
            seed[j]=constrain(j,seed[j]);
            if(!std::isfinite(seed[j]))return std::nullopt;
        }
    }
    if(!std::all_of(seed.begin(),seed.end(),[](double v){return std::isfinite(v);}))return std::nullopt;
    for(size_t index:salts) {
        // Keep oxygen and the halogen at their pure vapor bounds. Solve
        // the saturation equation for the metal potential first. Otherwise
        // a metal hydroxide can suppress steam in the initial guess when
        // the salt vapor was excluded. Newton still varies every potential.
        const auto* salt=model.solids[index];
        const auto binary=binary_phase(active,salt);
        const double shift=solid_residual(model,index,seed);
        if(!binary || shift>=0)return std::nullopt;
        const auto halogen=exchange_halogen(salt->atoms);
        if(!halogen)return std::nullopt;
        const auto metal=active[binary->first]==*halogen ? binary->second : binary->first;
        seed[metal]+=shift/salt->atoms[active[metal]];
    }
    // At saturation the carbon potential equals the pure condensed phase
    // potential. Apply that bound before considering mixed gas carriers.
    const auto carbon=*element_index("C");
    const bool carbon_active=mode==GasSeed::saturated_carbon;
    if(carbon_active) {
        for(size_t j=0;j<dim;++j)if(active[j]==carbon)
            seed[j]=std::min(seed[j],model.solid_g.front());
    }
    for(size_t j=0;j<dim;++j) {
        if(carbon_active && active[j]==carbon)continue;
        if(!salts.empty() && active[j]!=carbon && active[j]!=*element_index("H"))continue;
        seed[j]=constrain(j,seed[j]);
    }
    // Lowering a shared element later in the sweep can leave earlier
    // elements without an appreciable carrier. Retighten each upper bound
    // with all other potentials held at their new feasible values.
    if(mode==GasSeed::retighten || mode==GasSeed::mixed_carrier)
        for(size_t j=0;j<dim;++j)seed[j]=constrain(j,std::numeric_limits<double>::infinity());
    if(!std::all_of(seed.begin(),seed.end(),[](double v){return std::isfinite(v);}))return std::nullopt;
    seed.push_back(std::log(model.scale));
    if(model.req.ionized) {
        // With only singly charged free gases, the positive and negative
        // log sums shift by +lambda and -lambda. Balance the two groups
        // analytically before Newton so trace ions cannot displace the
        // neutral carriers from the initial elemental balances.
        seed.push_back(0);
        if(model.fixed_positive_charge || model.fixed_negative_charge) {
            if(!seed_fixed_charge(model,seed))return std::nullopt;
        } else seed.back()=-0.5*evaluate(model,{},seed).residual.back();
    }
    return seed;
}

// Center the most strongly coupled two or three elements. The other rows
// enforce full elemental ratios, including any contribution from mixed gases.
struct CenteredDilution { std::vector<int> reactive,carriers; };
std::optional<CenteredDilution> centered_dilution(const Model& model,bool retry_vapor) {
    if(!model.req.fixed_species.empty())return std::nullopt;
    CenteredDilution out;
    if(model.req.ionized) {
        // Steam and carbon dioxide can carry nearly the entire oxygen
        // inventory. Center on the corresponding pair or triple and keep
        // all other elements, including those in ions, in ratio equations.
        if(model.active_elements.size()<3)return std::nullopt;
        bool has_oxygen=false;
        for(int e:model.active_elements) {
            const auto symbol=element_symbols[e];
            if(symbol=="O")has_oxygen=true;
            if(symbol=="C" || symbol=="H" || symbol=="O")out.reactive.push_back(e);
            else out.carriers.push_back(e);
        }
        if(has_oxygen && out.reactive.size()>=2)return out;
        if(!retry_vapor)return std::nullopt;
        // A single molecular pair (e.g. GeO in Ar) can hide the free
        // atoms in the ordinary Newton balances. Center just this pair.
        // All gases, including the other elements' ions, still contribute
        // to the full charge equation and the carrier ratios.
        std::set<int> coupled;
        for(const auto* gas:model.gases) {
            checkpoint(model.req.budget);
            int first=-1;
            for(int e:model.active_elements)if(gas->atoms[e]>0) {
                if(first<0)first=e;
                else {
                    coupled.insert(first);coupled.insert(e);
                    if(coupled.size()>2)return std::nullopt;
                }
            }
        }
        if(coupled.size()!=2)return std::nullopt;
        out={};
        for(int e:model.active_elements)
            (coupled.count(e)?out.reactive:out.carriers).push_back(e);
        return out;
    }
    for(int element:model.active_elements) {
        checkpoint(model.req.budget);
        const Species* carrier=nullptr;
        bool independent=true;
        for(const auto* gas:model.gases)if(gas->atoms[element]>0) {
            checkpoint(model.req.budget);
            if(carrier || gas->charge) {independent=false;break;}
            carrier=gas;
            for(size_t e=0;e<element_count;++e)
                if(e!=static_cast<size_t>(element) && gas->atoms[e]!=0) {independent=false;break;}
            if(!independent)break;
        }
        (independent && carrier?out.carriers:out.reactive).push_back(element);
    }
    // At low temperatures H2O and CO2 can account for almost the entire
    // oxygen inventory. Eliminate their contributions symbolically before
    // comparing the two signs of the O - H/2 - 2C trace balance. Other
    // elements still enter every log sum, including all mixed species.
    if(out.reactive.size()>3) {
        const auto present=[&](std::string_view name) {
            return std::find(out.reactive.begin(),out.reactive.end(),static_cast<int>(*element_index(name)))!=out.reactive.end();
        };
        if(present("C") && present("H") && present("O")) {
            CenteredDilution projected{{},out.carriers};
            for(int e:out.reactive) {
                const auto symbol=element_symbols[e];
                if(symbol=="C" || symbol=="H" || symbol=="O")projected.reactive.push_back(e);
                else {
                    const bool pure=std::any_of(model.gases.begin(),model.gases.end(),[&](const Species* gas) {
                        checkpoint(model.req.budget);
                        return gas->atoms[e]>0 && std::none_of(model.active_elements.begin(),model.active_elements.end(),
                            [&](int other){return e!=other && gas->atoms[other]>0;});
                    });
                    if(!pure)return std::nullopt;
                    projected.carriers.push_back(e);
                }
            }
            return projected;
        }
    }
    if(out.reactive.size()==4) {
        // A fourth element with its own pure gas and at most one reaction
        // partner can use a separate ratio row (e.g. Xe, Xe2, XeO3, XeO4).
        // Require an unambiguous split. Mixed species stay in every sum and
        // derivative, including the centered balances of the other elements.
        auto separate=out.reactive.end();
        for(auto it=out.reactive.begin();it!=out.reactive.end();++it) {
            std::set<int> partners;
            bool pure=false;
            for(const auto* gas:model.gases)if(gas->atoms[*it]>0) {
                checkpoint(model.req.budget);
                bool mixed=false;
                for(int other:out.reactive)if(other!=*it && gas->atoms[other]>0) {
                    partners.insert(other);
                    mixed=true;
                }
                if(!mixed)pure=true;
                if(partners.size()>1)break;
            }
            if(!pure || partners.size()>1)continue;
            if(separate!=out.reactive.end())return std::nullopt;
            separate=it;
        }
        if(separate!=out.reactive.end()) {
            out.carriers.push_back(*separate);
            out.reactive.erase(separate);
        }
    }
    // Three free elements need the same retry on the final dominant gases,
    // even when there are no separate ratio rows. A lone pair has its own solver.
    if(out.reactive.size()!=3 && (out.reactive.size()!=2 || out.carriers.empty()))return std::nullopt;
    return out;
}

// The sign and log coefficient of each gas are independent of the Newton
// step. Keep terms in catalog order, including all mixed species.
using DilutionGroup=std::vector<std::pair<size_t,double>>;
struct DilutionGroups {
    DilutionGroup all,reference;
    std::vector<std::pair<DilutionGroup,DilutionGroup>> balances;
    std::vector<DilutionGroup> carriers;

    DilutionGroups(const Model& model,const CenteredDilution& dilution,const std::vector<Vector>& rows) {
        const auto prepare=[&](auto coefficient,int sign) {
            DilutionGroup terms;
            for(size_t i=0;i<model.gases.size();++i) {
                checkpoint(model.req.budget);
                const double c=coefficient(i);
                if(sign*c>0)terms.emplace_back(i,std::log(std::abs(c)));
            }
            return terms;
        };
        const auto element=[&](int e) {
            return prepare([&](size_t i){return model.gases[i]->atoms[e];},1);
        };
        all=prepare([](size_t){return 1.;},1);
        reference=element(dilution.reactive.front());
        for(const auto& row:rows) {
            const auto coefficient=[&](size_t i){return row[i];};
            balances.push_back({prepare(coefficient,1),prepare(coefficient,-1)});
        }
        for(int e:dilution.carriers)carriers.push_back(element(e));
    }
};

LogGroup log_group(const Model& model,const Vector& logweights,const DilutionGroup& terms) {
    checkpoint(model.req.budget);
    const size_t count=model.active_elements.size(),dim=count+(model.req.ionized?1:0);
    double maximum=-std::numeric_limits<double>::infinity();
    // Bound the work between cancellation checks without reading the clock
    // for every coefficient of every Newton trial.
    for(size_t k=0;k<terms.size();++k) {
        if((k&15u)==0)checkpoint(model.req.budget);
        const auto& [i,offset]=terms[k];
        maximum=std::max(maximum,logweights[i]+offset);
    }
    if(!std::isfinite(maximum))throw TPNumericalError("Centered balance lacks a finite sign group");
    double sum=0;Vector mean(dim,0);
    for(size_t k=0;k<terms.size();++k) {
        if((k&15u)==0)checkpoint(model.req.budget);
        const auto& [i,offset]=terms[k];
        const double w=std::exp(logweights[i]+offset-maximum);
        sum+=w;
        for(size_t j=0;j<count;++j)mean[j]+=w*model.gases[i]->atoms[model.active_elements[j]];
        if(model.req.ionized)mean[count]+=w*model.gases[i]->charge;
    }
    if(!std::isfinite(sum)||sum<=0)throw TPNumericalError("Centered balance is outside numerical range");
    for(double& v:mean)v/=sum;
    checkpoint(model.req.budget);
    return {maximum+std::log(sum),std::move(mean)};
}

CenteredEvaluation evaluate_centered_dilution(const Model& model,const Vector& x,
                                             const CenteredDilution& dilution,const DilutionGroups& groups) {
    const size_t count=model.active_elements.size(), dim=count+(model.req.ionized?1:0);
    Vector weights(model.gases.size());
    for(size_t i=0;i<weights.size();++i) {
        checkpoint(model.req.budget);
        weights[i]=-model.gas_g[i];
        for(size_t j=0;j<count;++j)weights[i]+=model.gases[i]->atoms[model.active_elements[j]]*x[j];
        if(model.req.ionized)weights[i]+=model.gases[i]->charge*x[count+1];
        if(!std::isfinite(weights[i]))throw TPNumericalError("Centered gas potential is non-finite");
    }
    // Only the symbolic reactive coefficients use a reduced element view.
    // Every log group retains the full element moments for the full Jacobian.
    const auto all=log_group(model,weights,groups.all);
    CenteredEvaluation out{Vector(dim),Matrix(dim,Vector(dim)),std::move(weights),all.logsum};
    const int reference=dilution.reactive.front();
    LogGroup reference_amount;
    if(model.req.volume_m3) {
        reference_amount=log_group(model,out.logweights,groups.reference);
        out.residual[0]=reference_amount.logsum-centered_volume_target(model,reference);
        out.jacobian[0]=reference_amount.mean;
    } else set_centered_state_equation(model,all,out);
    size_t row=1;
    for(const auto& [plus,minus]:groups.balances) {
        const auto positive=log_group(model,out.logweights,plus);
        const auto negative=log_group(model,out.logweights,minus);
        out.residual[row]=positive.logsum-negative.logsum;
        for(size_t j=0;j<dim;++j)out.jacobian[row][j]=positive.mean[j]-negative.mean[j];
        ++row;
    }
    if(!model.req.volume_m3)reference_amount=log_group(model,out.logweights,groups.reference);
    for(size_t i=0;i<dilution.carriers.size();++i) {
        checkpoint(model.req.budget);
        const int carrier=dilution.carriers[i];
        const auto amount=log_group(model,out.logweights,groups.carriers[i]);
        out.residual[row]=amount.logsum-reference_amount.logsum-
            (std::log(model.req.element_moles[carrier])-std::log(model.req.element_moles[reference]));
        for(size_t j=0;j<dim;++j)out.jacobian[row][j]=amount.mean[j]-reference_amount.mean[j];
        ++row;
    }
    return out;
}

double solve_centered_dilution(const Model& model,Vector& x,const CenteredDilution& dilution,
                              const std::vector<Vector>& balances,unsigned& iterations,unsigned limit) {
    const size_t count=model.active_elements.size(), dim=count+(model.req.ionized?1:0);
    const int reference=dilution.reactive.front();
    if(iterations>=limit)throw TPNumericalError("Centered gas iteration limit reached");
    const DilutionGroups groups(model,dilution,balances);
    std::optional<CenteredEvaluation> state;
    while(iterations<limit) {
        checkpoint(model.req.budget);
        ++iterations;
        if(!state)state=evaluate_centered_dilution(model,x,dilution,groups);
        const double norm=max_abs(state->residual);
        if(norm<1e-11) {
            double mean=0;
            for(size_t i=0;i<model.gases.size();++i)
                mean+=std::exp(state->logweights[i]-state->logz)*model.gases[i]->atoms[reference];
            if(!std::isfinite(mean)||mean<=0)throw TPNumericalError("Centered gas amount is unrepresentable");
            x[count]=std::log(model.req.element_moles[reference])-std::log(mean);
            if(!std::isfinite(x[count]))throw TPNumericalError("Centered gas amount is unrepresentable");
            return norm;
        }
        Vector rhs=std::move(state->residual);for(double& value:rhs)value=-value;
        Vector step;
        try {step=linear_solve(std::move(state->jacobian),std::move(rhs),model.req.budget);}
        catch(const std::runtime_error& e) {throw TPNumericalError(std::string("Centered gas: ")+e.what());}
        const double largest=max_abs(step);
        double alpha=largest>2?2/largest:1;
        if(!std::isfinite(alpha)||alpha<=0)throw TPNumericalError("Centered gas step is unrepresentable");
        bool accepted=false;
        for(unsigned backtrack=0;backtrack<=20 && alpha>0;++backtrack,alpha*=.5) {
            checkpoint(model.req.budget);
            Vector trial=x;for(size_t j=0;j<dim;++j)trial[j<count?j:count+1]+=alpha*step[j];
            try {
                auto next=evaluate_centered_dilution(model,trial,dilution,groups);
                if(max_abs(next.residual)<norm*(1-1e-4*alpha)) {
                    // This evaluation already contains the full Jacobian at the accepted point.
                    state=std::move(next);
                    x=std::move(trial);accepted=true;break;
                }
            } catch(const TPNumericalError&) {}
        }
        if(!accepted)throw TPNumericalError("Centered gas iteration failed to decrease residual");
    }
    throw TPNumericalError("Centered gas iteration limit reached");
}

} // namespace

void detail::verify_solution_traces(const Request& req,const std::vector<int>& coupled,
                                    const std::vector<const Species*>& ordered,const Result& result) {
    if(coupled.size()!=3 || ordered.size()!=result.amounts.size())
        throw TPNumericalError("Invalid ternary solution dimensions");
    Model model{req,coupled,{},{},{},{},1.};
    for(const auto* phase:ordered)
        (phase->condensed?model.solids:model.gases).push_back(phase);
    verify_centered_three_balances(model,result);
}

using Retry=detail::PhaseTrial;
enum class detail::PhaseTrial {
    none, saturation, fixed_charge, fixed_neutral, atomic_ion, mixed_carrier, gas_first, molecular_vapor, ternary, phase_seed,
    required_phase, projected, vapor_projection, exchange, paired_seed,
    other_exchange, other_seed, cross_a, cross_b, phase_balances, vapor_balances, ion_phase_seed, fixed_projection, trace_phase,
    interior_vapor, release_solid, trace_vapor, release_phase, trace_condensate, release_per_atom
};
// When a signed element balance is exactly zero and all coefficients
// have one sign, each nonzero coefficient forces a zero amount. A log
// gas fraction cannot represent this boundary of the feasible set.
static std::vector<const Species*> remove_forced_zeros(Model& model) {
    std::vector<const Species*> zeros;
    if(!model.req.allow_forced_zeros || model.req.ionized || !model.req.fixed_species.empty() ||
       model.gases.empty() || model.active_elements.size()<2)return zeros;
    // With a pure carrier for every element a one-sided projection
    // cannot sum to zero. Skip the search in unrestricted catalogs.
    std::array<bool,element_count> pure{};
    for(const auto* gas:model.gases) {
        checkpoint(model.req.budget);
        int single=-1;
        for(int e:model.active_elements)if(gas->atoms[e]>0) {
            if(single!=-1) {single=-1;break;}
            single=e;
        }
        if(single!=-1)pure[single]=true;
    }
    if(std::all_of(model.active_elements.begin(),model.active_elements.end(),[&](int e){return pure[e];}))
        return zeros;
    const auto retain=[&](auto& rows,Vector& energies,const Vector& differences) {
        size_t kept=0;
        for(size_t i=0;i<rows.size();++i) {
            checkpoint(model.req.budget);
            if(differences[i]!=0)zeros.push_back(rows[i]);
            else {
                rows[kept]=rows[i];
                if(!energies.empty())energies[kept]=energies[i];
                ++kept;
            }
        }
        rows.resize(kept);
        if(!energies.empty())energies.resize(kept);
    };
    // Each certificate removes at least one species. A second balance
    // can become one-sided after the first reduction.
    while(!model.gases.empty()) {
        std::optional<PairedPhase> pair;
        try {
            pair=paired_phase(model,model.req.element_moles,PairMode::boundary);
        } catch(const TPNumericalError&) {
            // No reduction without an exact sign certificate.
            break;
        }
        if(!pair)break;
        retain(model.gases,model.gas_g,pair->difference);
        retain(model.solids,model.solid_g,pair->solid_difference);
    }
    return zeros;
}

std::vector<const Species*> detail::reduce_neutral_candidates(const ElementVector& feed,
        std::vector<const Species*>& gases,std::vector<const Species*>& solids,const CalculationBudget* budget) {
    for(const auto* group:{&gases,&solids})for(const auto* row:*group) {
        checkpoint(budget);
        if(row->charge)return {};
    }
    Request request;
    request.element_moles=feed;
    request.allow_forced_zeros=true;
    request.budget=budget;
    Model model{request,{},std::move(gases),std::move(solids),{},{},0};
    for(size_t e=0;e<element_count;++e)
        if(feed[e]>0)model.active_elements.push_back(static_cast<int>(e));
    auto zeros=remove_forced_zeros(model);
    gases=std::move(model.gases);
    solids=std::move(model.solids);
    return zeros;
}

static Result solve_equilibrium(const Request&,const std::vector<Species>&,unsigned,Retry);

static Result solve_pure_groups(const Request& req,const std::vector<Species>& data,
                                const std::exception_ptr& original) {
    // Even callers without a deadline must not leave the fallback's nested
    // phase search unbounded. An explicit caller deadline remains authoritative.
    const auto local_budget=req.budget ? nullptr : std::make_unique<CalculationBudget>(CalculationBudget::Clock::now()+std::chrono::seconds(5));
    const auto budget=req.budget ? req.budget : local_budget.get();
    try {
        IdealTPRequest trial;trial.temperature_K=req.temperature_K;trial.pressure_Pa=req.pressure_Pa;
        trial.element_moles=req.element_moles;trial.budget=budget;
        Model verification{req,{},{},{},{},{},0};
        for(size_t e=0;e<element_count;++e)
            if(req.element_moles[e]>0)verification.active_elements.push_back(static_cast<int>(e));
        for(const auto& name:req.candidates) {
            checkpoint(budget);
            const auto& species=find_species_with_budget(data,name,budget);
            bool compatible=true;
            for(size_t e=0;e<element_count;++e)if(species.atoms[e]>0 && req.element_moles[e]==0)compatible=false;
            if(!compatible)continue;
            if(species.synthetic || (species.charge && (!req.ionized || species.condensed)))std::rethrow_exception(original);
            (species.condensed?verification.solids:verification.gases).push_back(&species);
        }
        std::vector<const Species*> zero_phases;
        if(req.allow_forced_zeros && !req.ionized && req.fixed_species.empty())
            zero_phases=detail::reduce_neutral_candidates(req.element_moles,verification.gases,verification.solids,budget);
        for(const auto* phase:verification.solids)trial.condensed_groups.push_back({phase->name});
        for(const auto* gas:verification.gases)trial.gas_species.push_back(gas->name);
        if(trial.gas_species.empty() || trial.condensed_groups.empty())std::rethrow_exception(original);
        // A singleton group is a pure phase. The ionized solver eliminates
        // the charge potential for the whole gas at every Newton step.
        auto alternative=[&] {
            if(!req.volume_m3)return req.ionized ? solve_ion_ideal_tp(trial,data) : solve_ideal_tp(trial,data);
            IdealTVRequest tv{req.temperature_K,*req.volume_m3,req.element_moles,trial.gas_species,
                              trial.condensed_groups,budget};
            return req.ionized ? detail::solve_ion_pure_tv(tv,data) : solve_ideal_tv(tv,data);
        }();
        auto& result=alternative.result;
        if(result.amounts.size()!=trial.gas_species.size()+trial.condensed_groups.size() ||
           alternative.phase_indices.size()!=result.amounts.size() || result.ionized!=req.ionized || result.ideal_solution_model ||
           !std::isfinite(result.max_kkt_residual) || result.max_kkt_residual<0 || result.max_kkt_residual>1e-8)
            std::rethrow_exception(original);
        double gas=0;
        for(size_t i=0;i<result.amounts.size();++i) {
            checkpoint(budget);
            const bool condensed=i>=trial.gas_species.size();
            const size_t phase=condensed?i-trial.gas_species.size()+1:0;
            const auto& expected=condensed?trial.condensed_groups[phase-1][0]:trial.gas_species[i];
            const auto& amount=result.amounts[i];
            const int charge=req.ionized ? find_species_with_budget(data,expected,budget).charge : 0;
            if(amount.name!=expected || amount.condensed!=condensed || amount.charge!=charge || amount.solution_group!=0 ||
               alternative.phase_indices[i]!=phase || !std::isfinite(amount.moles) || amount.moles<0)
                std::rethrow_exception(original);
            if(!condensed)gas+=amount.moles;
        }
        const double volume=gas*gas_constant*req.temperature_K/result.pressure_Pa;
        if(!std::isfinite(gas) || gas<=0 || !std::isfinite(volume) || volume<=0 ||
           (req.volume_m3 && std::abs(volume / *req.volume_m3-1)>1e-9) ||
           !std::isfinite(result.properties.ideal_gas_volume_m3) ||
           std::abs(result.properties.ideal_gas_volume_m3/volume-1)>1e-9)
            std::rethrow_exception(original);
        verify_centered_balances(verification,result);
        if(verification.active_elements.size()==3)verify_centered_three_balances(verification,result);
        for(const auto* phase:zero_phases)result.amounts.push_back({phase->name,phase->condensed,0.});
        return std::move(result);
    } catch(const CalculationCancelled&) { throw; }
      catch(const std::exception&) { std::rethrow_exception(original); }
}

static Result solve_primary(const Request& req, const std::vector<Species>& data) {
    try { return solve_with_iteration_limit(req, data, 1000); }
    catch(const TPNumericalError& failure) {
        const auto original=std::current_exception();
        if(req.ionized && !req.fixed_species.empty()) {
            try { return solve_equilibrium(req,data,1000,Retry::fixed_charge); }
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {std::rethrow_exception(original);}
        }
        if(!dynamic_cast<const SingularNewton*>(&failure))throw;
        if(req.ionized || req.volume_m3 || !req.fixed_species.empty())std::rethrow_exception(original);
        return solve_pure_groups(req,data,original);
    }
}

Result solve(const Request& req,const std::vector<Species>& data) {
    return detail::EquilibriumProbe{}(req,data);
}

Result detail::EquilibriumProbe::operator()(const Request& req,const std::vector<Species>& data) {
    const auto present=std::count_if(req.element_moles.begin(),req.element_moles.end(),[](double n){return n>0;});
    const bool phase_trials=present>=4 && !req.volume_m3 && req.fixed_species.empty();
    // Adjacent temperatures often exhaust several Newton attempts before
    // reaching the same feasible phase set. Solve from scratch with the
    // previous successful seed first. Fall back to the full search on failure.
    if(phase_trials && preferred) {
        try {return solve_equilibrium(req,data,1000,*preferred);}
        catch(const CalculationCancelled&) {throw;}
        catch(const std::runtime_error&) {preferred.reset();}
    }
    // With steam excluded in a C/H/O plasma, an oxygen-bearing
    // condensate can set the gas balance. Start from the projected
    // phases or the interior gas seed before the carbon-only trial.
    const auto contains=[&](const char* name) {
        return std::find(req.candidates.begin(),req.candidates.end(),name)!=req.candidates.end();
    };
    Retry initial=Retry::none;
    if(present==3 && req.ionized && req.fixed_species.empty() && req.element_moles[*element_index("C")] &&
       req.element_moles[*element_index("H")] && req.element_moles[*element_index("O")] &&
       !contains("H2O") && contains("H2O2")) {
        initial=contains("H2O2(c)") ? Retry::phase_balances : Retry::interior_vapor;
        try {return solve_equilibrium(req,data,1000,initial);}
        catch(const CalculationCancelled&) {throw;}
        catch(const std::runtime_error&) {}
    }
    try {return solve_primary(req,data);}
    catch(const TPNumericalError& failure) {
        const auto original=std::current_exception();
        const bool oxyhalide=present>=3 && req.element_moles[*element_index("O")] && has_halogen(req.element_moles);
        // A single oxyhalide can carry the full reactive feed. In that case
        // repeated saturated trials can exhaust the inverse search budget.
        const bool early_vapor=oxyhalide && req.fixed_species.empty() &&
            std::any_of(req.candidates.begin(),req.candidates.end(),[&](const auto& name){
                const auto& gas=find_species_with_budget(data,name,req.budget);
                if(gas.condensed || gas.charge || !has_halogen(gas.atoms))return false;
                const auto o=*element_index("O");
                if(!gas.atoms[o])return false;
                const double amount=req.element_moles[o]/gas.atoms[o];
                unsigned atom_types=0;
                for(size_t e=0;e<gas.atoms.size();++e)if(gas.atoms[e]) {
                    if(req.element_moles[e]!=amount*gas.atoms[e])return false;
                    ++atom_types;
                }
                return atom_types>=3;
            });
        if(early_vapor) {
            try {return solve_equilibrium(req,data,1000,Retry::interior_vapor);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        }
        if(present>=2) {
            try {return solve_equilibrium(req,data,1000,Retry::saturation);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        } else if(!req.ionized || req.fixed_species.empty())throw;
        if(!req.fixed_species.empty()) {
            if(present>=2 && req.ionized && dynamic_cast<const NewtonLimit*>(&failure)) {
                try {return solve_equilibrium(req,data,1000,Retry::fixed_neutral);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
            // Without a free neutral atom the first Jacobian can be
            // singular. Try atomic ions, then neutral molecules.
            if(req.ionized) {
                try {return solve_equilibrium(req,data,1000,Retry::atomic_ion);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            } else if(dynamic_cast<const SingularNewton*>(&failure)) {
                try {return solve_equilibrium(req,data,1000,Retry::required_phase);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
            if(present>=2)for(const auto retry:{Retry::mixed_carrier,Retry::fixed_projection}) {
                try {return solve_equilibrium(req,data,1000,retry);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
        } else {
            // The saturation search requires an active solid. Above the last
            // phase transition the vapor can be the stable state instead.
            // Keep all solids in the model for the final stability test.
            try {return solve_equilibrium(req,data,1000,Retry::gas_first);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        }
        // The saturation equations can also recover a trace balance that
        // was lost when subtracting two large amounts after Newton converged.
        const bool retry_newton=dynamic_cast<const SingularNewton*>(&failure) || dynamic_cast<const NewtonLimit*>(&failure);
        if(oxyhalide) {
            // A second metal can require a different independent balance
            // or an initial phase set containing an exchange product.
            for(const auto retry:{Retry::exchange,Retry::paired_seed,Retry::other_seed,
                                  Retry::other_exchange,Retry::cross_a,Retry::cross_b}) {
                if(retry==Retry::other_seed && present<5)break;
                if(retry==Retry::other_exchange && (present<6 || exchange_halogen(req.element_moles)))break;
                if(retry==Retry::exchange && present<4)continue;
                try {return solve_equilibrium(req,data,1000,retry);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
        }
        const auto final_attempts=[&]() -> Result {
            if(present>=3)for(const auto retry:{Retry::phase_balances,Retry::vapor_balances,
                                                Retry::ion_phase_seed,Retry::interior_vapor,Retry::release_solid}) {
                if(retry==initial)continue;
                if(retry==Retry::interior_vapor && (early_vapor || !req.fixed_species.empty()))continue;
                if(retry==Retry::release_solid && (req.fixed_species.empty() || req.volume_m3))continue;
                if(retry==Retry::ion_phase_seed && (!req.ionized || req.fixed_species.empty()))continue;
                try {return solve_equilibrium(req,data,1000,retry);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
            if(present>=2 && !req.ionized) {
                try {return solve_equilibrium(req,data,1000,Retry::trace_phase);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
            if(phase_trials) {
                for(const auto retry:{Retry::trace_vapor,Retry::release_phase,Retry::trace_condensate,Retry::release_per_atom}) {
                    try {
                        auto state=solve_equilibrium(req,data,1000,retry);
                        preferred=retry;
                        return state;
                    }
                    catch(const CalculationCancelled&) {throw;}
                    catch(const std::runtime_error&) {}
                }
            }
            std::rethrow_exception(original);
        };
        if(!req.fixed_species.empty())return final_attempts();
        if(present==3) {
            try {return solve_equilibrium(req,data,1000,Retry::ternary);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        }
        if(retry_newton && (req.ionized || req.volume_m3 || dynamic_cast<const NewtonLimit*>(&failure))) {
            try {return solve_pure_groups(req,data,original);}
            catch(const CalculationCancelled&) {throw;}
            catch(const TPNumericalError&) {}
        }
        if(present==3) {
            try {return solve_equilibrium(req,data,1000,Retry::vapor_projection);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        }
        // A carrier can leave three coupled elements even in a larger
        // inventory. Keep the same centered trace checks on each trial.
        if(present>=4) {
            for(const auto retry:{Retry::ternary,Retry::phase_seed,Retry::projected}) {
                try {return solve_equilibrium(req,data,1000,retry);}
                catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error&) {}
            }
        }
        // DEL can remove the only pure neutral vapor just as FIX does.
        // Try the alternate molecular projection last so a poorly
        // conditioned projection cannot displace a verified solution.
        if(present>=2)for(const auto retry:{Retry::mixed_carrier,Retry::molecular_vapor}) {
            try {return solve_equilibrium(req,data,1000,retry);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error&) {}
        }
        return final_attempts();
    }
}

Result solve_with_iteration_limit(const Request& full_req, const std::vector<Species>& data,
                                  unsigned max_iterations) {
    return solve_equilibrium(full_req,data,max_iterations,Retry::none);
}

using FixedAmounts=std::vector<std::pair<const Species*,double>>;

// Two binary salts can carry almost the whole inventory. Resolve the
// remaining excess only for an interior balance: a one-sided constraint
// forcing products to zero needs a separate boundary solve.
static bool shared_halogen(const Model& model,const Request& original,const FixedAmounts& fixed) {
    const auto element=exchange_halogen(model.req.element_moles);
    if(!element)return false;
    const auto& active=model.active_elements;
    // At most three signed coefficients per formula and two formulas
    // per ion pair. Keep their products and sums exact in a double.
    const auto integral=[&](const Species* species) {
        checkpoint(model.req.budget);
        for(int e:active) {
            const double n=species->atoms[e];
            if(n!=std::trunc(n) || n>0x1p25)return false;
        }
        return true;
    };
    for(const auto& item:fixed)if(!integral(item.first))return false;
    if(!std::all_of(model.solids.begin(),model.solids.end(),integral) ||
       !std::all_of(model.gases.begin(),model.gases.end(),integral))return false;
    Vector direction(active.size());
    size_t salts=0;
    for(const auto* phase:model.solids) {
        checkpoint(model.req.budget);
        const double count=phase->atoms[*element];
        if(!count)continue;
        const auto pair=binary_phase(active,phase);
        if(!pair)continue;
        const bool left=active[pair->first]==static_cast<int>(*element);
        const auto metal=left ? pair->second : pair->first;
        if(phase->atoms[active[metal]]!=1)return false;
        if(!direction[metal])++salts;
        else if(direction[metal]!=count)return false;
        direction[metal]=count;
        direction[left ? pair->first : pair->second]=-1;
    }
    if(salts!=2)return false;
    const auto excess=[&](const Species& phase) {
        double d=0;
        for(size_t j=0;j<active.size();++j)d+=direction[j]*phase.atoms[active[j]];
        return d;
    };
    bool positive=false,negative=false;
    const auto include=[&](double d) {positive|=d>0;negative|=d<0;};
    for(const auto* phase:model.solids)include(excess(*phase));
    for(const auto* gas:model.gases) {
        checkpoint(model.req.budget);
        if(!gas->charge)include(excess(*gas));
        if(gas->charge==1)for(const auto* ion:model.gases) {
            checkpoint(model.req.budget);
            if(ion->charge==-1)include(excess(*gas)+excess(*ion));
        }
    }
    if(positive && negative)return true;
    const double target=detail::fixed_feed_target(direction,original,active,fixed);
    return target>0 ? positive : target<0 && negative;
}

static double mixture_pressure(const Request& req,double total_gas) {
    double solved_pressure=req.pressure_Pa;
    if(req.volume_m3) {
        solved_pressure=std::exp(std::log(total_gas)+std::log(gas_constant)+std::log(req.temperature_K)-std::log(*req.volume_m3));
        if(!std::isfinite(solved_pressure)||solved_pressure<=0)throw std::runtime_error("TV pressure outside numerical range");
    }
    return solved_pressure;
}

static double element_balance_tolerance(double moles) {
    return moles>0 ? moles*1e-9 : 1e-15;
}

// A nonnegative mixture cannot have a higher A/B ratio than every free
// carrier of A. Compare cross products, allowing both full-feed balance
// tolerances and extra room for rounding when subtracting the FIX amounts.
static void check_fixed_pair(const Model& model,const ElementVector& feed) {
    if(model.active_elements.size()!=2)return;
    const auto& free=model.req.element_moles;
    for(std::size_t i=0;i<2;++i) {
        const int a=model.active_elements[i],b=model.active_elements[1-i];
        const double lower=free[a]-2*element_balance_tolerance(feed[a]);
        const double upper=free[b]+2*element_balance_tolerance(feed[b]);
        if(lower<=0)continue;
        bool found=false;
        const auto insufficient=[&](const Species* species) {
            checkpoint(model.req.budget);
            if(species->atoms[a]==0)return true;
            found=true;
            if(species->atoms[b]==0)return false;
            const double required=lower*species->atoms[b];
            const double available=upper*species->atoms[a];
            return std::isnormal(required) && std::isnormal(available) && required>available;
        };
        if(std::all_of(model.gases.begin(),model.gases.end(),insufficient) &&
           std::all_of(model.solids.begin(),model.solids.end(),insufficient) && found)
            throw std::runtime_error("FIX: не хватает "+std::string(element_symbols[b])+
                ", чтобы распределить остаток "+std::string(element_symbols[a])+
                " по доступным веществам. Проверьте FIX и список продуктов.");
    }
}

static void verify_elements(const Request& req,const std::vector<Species>& data,Result& result) {
    // Resolve each product once, retaining the original summation order for every element.
    std::vector<const Species*> products;
    products.reserve(result.amounts.size());
    for (const auto& amount : result.amounts) {
        checkpoint(req.budget);
        if (!std::isfinite(amount.moles) || amount.moles < 0) throw std::runtime_error("Invalid equilibrium amount");
        products.push_back(&find_species_with_budget(data, amount.name, req.budget));
    }
    for (size_t e = 0; e < element_count; ++e) {
        checkpoint(req.budget);
        double total = 0;
        for (size_t i = 0; i < products.size(); ++i) {
            checkpoint(req.budget);
            total += result.amounts[i].moles * products[i]->atoms[e];
        }
        result.element_residuals_mol[e] = total - req.element_moles[e];
        const double tol=element_balance_tolerance(req.element_moles[e]);
        if (std::abs(result.element_residuals_mol[e]) > tol) throw std::runtime_error("Element balance failed verification");
    }
}

static void finish_mixture(const Request& req,const FixedAmounts& fixed,double total_gas,
                           double log_pressure,Result& result) {
    for(const auto& item:fixed) {
        checkpoint(req.budget);
        const double n=item.second;
        if(n==0)continue;
        if(req.volume_m3 && item.first->condensed)result.gas_only_condensed_volume_ignored=true;
        const auto p=nasa_properties(*item.first,req.temperature_K);
        result.properties.enthalpy_J+=n*p.h_J_mol;
        result.properties.entropy_J_per_K+=n*(p.s_J_mol_K-(item.first->condensed?0.0:gas_constant*(std::log(n)-std::log(total_gas)+log_pressure)));
        result.properties.frozen_heat_capacity_J_per_K+=n*p.cp_J_mol_K;
    }
    result.properties.gibbs_energy_J = result.properties.enthalpy_J - req.temperature_K*result.properties.entropy_J_per_K;
    result.properties.ideal_gas_volume_m3 = req.volume_m3
        ? std::exp(std::log(total_gas)+std::log(gas_constant)+std::log(req.temperature_K)-std::log(result.pressure_Pa))
        : (total_gas/req.pressure_Pa)*gas_constant*req.temperature_K;
    const auto& p = result.properties;
    if (!std::isfinite(p.enthalpy_J) || !std::isfinite(p.entropy_J_per_K) ||
        !std::isfinite(p.gibbs_energy_J) || !std::isfinite(p.frozen_heat_capacity_J_per_K) ||
        !std::isfinite(p.ideal_gas_volume_m3) || p.ideal_gas_volume_m3 <= 0)
        throw std::runtime_error("Non-finite or invalid mixture properties");
    if(req.volume_m3 && std::abs(result.properties.ideal_gas_volume_m3-*req.volume_m3)>1e-9*(*req.volume_m3))
        throw std::runtime_error("TV volume balance failed verification");
    checkpoint(req.budget);
}

// FIX determines the gas composition except for electrons required by
// neutrality. Free atoms, if any, must equilibrate among pure condensates.
static Result specified_mixture(const Request& req,const std::vector<Species>& data,
                                FixedAmounts& fixed,double net_charge,
                                const Model& model,unsigned max_iterations,
                                const std::vector<const Species*>& zero_ions={}) {
    double gas=model.fixed_gas_moles;
    const auto& free_gases=model.gases;
    if(!(gas>0))throw std::runtime_error("Fully specified FIX requires a positive gas amount");
    if(net_charge<0 || (net_charge>0 && free_gases.empty()))
        throw std::runtime_error("Fully specified FIX does not balance charge");
    if(!free_gases.empty()) {
        if(free_gases.size()!=1 || free_gases.front()->name!="e-")
            throw std::runtime_error("Unexpected free species in fully specified FIX");
        const double total=gas+net_charge;
        // A trace electron can be smaller than one ulp of the gas
        // total. It still has its own amount and its own charge check.
        if(!std::isfinite(total) || !(total>0))
            throw std::runtime_error("Total gas amount cannot be represented");
        gas=total;
        fixed.emplace_back(free_gases.front(),net_charge);
    }
    const double pressure=mixture_pressure(req,gas);
    Result result{req.temperature_K,pressure,{}, {},0.,0,{}};
    if(!model.active_elements.empty()) {
        // The fixed gas occupies all of V. At the resulting pressure the
        // remaining phases have no gas degrees of freedom or mixing term.
        // Require the same balance and stability certificate as for pure TP.
        Request residue{req.temperature_K,pressure,model.req.element_moles,{}};
        residue.budget=req.budget;
        auto phases=detail::try_condensed_tp(residue,model.active_elements,{{},{}},
                                             {model.solids,model.solid_g},max_iterations);
        if(!phases)throw std::runtime_error("FIX: condensed phase balance or stability could not be verified");
        result=std::move(*phases);
        result.gas_only_condensed_volume_ignored=req.volume_m3.has_value();
    }
    result.input_element_moles=req.element_moles;
    result.ionized=req.ionized;
    for(const auto& item:fixed)
        result.amounts.push_back({item.first->name,item.first->condensed,item.second,item.first->charge});
    for(const auto* ion:zero_ions)
        result.amounts.push_back({ion->name,false,0.,ion->charge});
    verify_elements(req,data,result);
    finish_mixture(req,fixed,gas,std::log(pressure)-std::log(standard_pressure),result);
    if(req.ionized) {
        result.charge_residual_mol=detail::FixedChargeGroup::residual(result.amounts);
        detail::verify_remaining_charge(result.amounts,req.fixed_species);
    }
    return result;
}

static Result solve_equilibrium(const Request& full_req,const std::vector<Species>& data,
                                unsigned max_iterations,Retry retry) {
    checkpoint(full_req.budget);
    Request req=full_req;
    if (!std::isfinite(req.temperature_K) || req.temperature_K <= 0)
        throw std::runtime_error("Temperature must be finite and positive");
    if(req.volume_m3) {
        if(!std::isfinite(*req.volume_m3) || *req.volume_m3<=0 || req.pressure_Pa!=0)
            throw std::runtime_error("TV requires finite positive volume and zero input pressure");
    } else if(!std::isfinite(req.pressure_Pa) || req.pressure_Pa<=0)
        throw std::runtime_error("Pressure must be finite and positive");
    if (req.candidates.empty() && req.fixed_species.empty()) throw std::runtime_error("Provide at least one candidate species");
    FixedAmounts fixed;
    double fixed_gas_moles=0;
    detail::FixedChargeGroup fixed_positive,fixed_negative;
    bool fixed_electron=false,shared_fixed_atoms=false;
    if(!req.fixed_species.empty()) {
        std::set<std::string> candidates;
        for(const auto& name:req.candidates) {
            checkpoint(req.budget);
            if(!candidates.insert(name).second)throw std::runtime_error("Duplicate candidate: "+name);
        }
        std::set<std::string> names;
        ElementVector used{};
        for(const auto& entry:req.fixed_species) {
            checkpoint(req.budget);
            if(!names.insert(entry.first).second)throw std::runtime_error("Duplicate fixed species: "+entry.first);
            if(!std::isfinite(entry.second) || entry.second<0 || (entry.second>0 && entry.second<std::numeric_limits<double>::min()))
                throw std::runtime_error("Invalid fixed species amount: "+entry.first);
            const auto& s=find_species_with_budget(data,entry.first,req.budget);
            if(s.charge && !req.ionized)throw std::runtime_error("Charged FIX requires ionized model: "+entry.first);
            if(s.charge && s.condensed)throw std::runtime_error("Charged condensed FIX is unsupported: "+entry.first);
            if(req.volume_m3 && s.condensed && !req.allow_fixed_condensate_volume)
                throw std::runtime_error("TV FIX supports gas species only: "+entry.first);
            bool has_atoms=false;
            for(size_t e=0;e<element_count;++e) {
                if(!std::isfinite(s.atoms[e]) || s.atoms[e]<0)throw std::runtime_error("Invalid fixed species composition: "+entry.first);
                has_atoms|=s.atoms[e]>0;
                const double contribution=s.atoms[e]*entry.second, sum=used[e]+contribution;
                if(!std::isfinite(contribution)||!std::isfinite(sum) ||
                   (s.atoms[e]>0 && entry.second>0 && contribution==0) ||
                   (used[e]>0 && contribution>0 && (sum==used[e]||sum==contribution)))
                    throw std::runtime_error("Fixed species element amount cannot be represented");
                used[e]=sum;
            }
            const bool electron=entry.first=="e-" && s.charge==-1 && !s.condensed && !has_atoms;
            if(!has_atoms && !electron)throw std::runtime_error("Fixed species has no element composition: "+entry.first);
            if(entry.first=="e-" && !electron)throw std::runtime_error("Invalid fixed electron record");
            fixed_electron|=electron && entry.second>0;
            (void)nasa_properties(s,req.temperature_K);
            if(s.charge && entry.second>0) {
                const double magnitude=std::abs(static_cast<double>(s.charge));
                const double amount=entry.second*magnitude;
                if(!std::isfinite(amount) || amount<std::numeric_limits<double>::min() ||
                   std::fma(entry.second,magnitude,-amount)!=0)
                    throw std::runtime_error("Fixed charge amount cannot be represented exactly");
                (s.charge>0?fixed_positive:fixed_negative).add(amount);
            }
            if(!s.condensed) {
                const double total=fixed_gas_moles+entry.second;
                if(!std::isfinite(total) || (fixed_gas_moles>0 && entry.second>0 && (total==fixed_gas_moles || total==entry.second)))
                    throw std::runtime_error("Fixed gas amount cannot be represented");
                fixed_gas_moles=total;
            }
            fixed.push_back({&s,entry.second});
        }
        for(size_t e=0;e<element_count;++e) {
            const double b=req.element_moles[e];
            if(!std::isfinite(b)||b<0 || used[e]>b)throw std::runtime_error("Fixed species exceed input element balance");
            const double remainder=b-used[e];
            if(used[e]>0 && remainder==b)throw std::runtime_error("Fixed species element remainder cannot be represented");
            if(used[e]>0 && remainder>0)shared_fixed_atoms=true;
            req.element_moles[e]=remainder;
        }
        req.candidates.erase(std::remove_if(req.candidates.begin(),req.candidates.end(),[&](const std::string& n){return names.count(n)!=0;}),req.candidates.end());
    }
    const bool fixed_positive_charge=!fixed_positive.empty();
    const bool fixed_negative_charge=!fixed_negative.empty();
    const bool release_phase=retry==Retry::release_phase || retry==Retry::release_per_atom;
    const bool interior_vapor=retry==Retry::interior_vapor || release_phase;
    const bool fixed_pressure_trial=retry==Retry::release_solid;
    const bool vapor_seed=retry==Retry::vapor_balances || interior_vapor;
    const bool trace_seed=retry==Retry::trace_vapor || retry==Retry::trace_condensate;
    const bool balance_phases=retry==Retry::phase_balances || trace_seed || fixed_pressure_trial || vapor_seed ||
                              retry==Retry::ion_phase_seed;
    if((fixed_pressure_trial || retry==Retry::ion_phase_seed) && !shared_fixed_atoms)
        throw TPNumericalError("No shared inventory for the phase seed");
    // A prescribed condensate changes the element targets just like a
    // fixed neutral gas, but contributes nothing to the gas pressure.
    if(balance_phases && !fixed.empty() &&
       ((!fixed_gas_moles && (fixed_pressure_trial || !shared_fixed_atoms)) ||
        fixed_positive_charge || fixed_negative_charge))
        throw TPNumericalError("No neutral fixed carrier for phase balances");
    // Round only the net charge. The residual may be much smaller
    // than either sign group and still require free charge carriers.
    const double fixed_net_charge=fixed_positive.difference(fixed_negative);
    Model model{req, {}, {}, {}, {}, {}, 0, fixed_gas_moles,
                std::max(0.0,fixed_net_charge),std::max(0.0,-fixed_net_charge)};
    for (size_t e = 0; e < element_count; ++e) {
        const double b = req.element_moles[e];
        if (!std::isfinite(b) || b < 0 || (b > 0 && b < 1e-12))
            throw std::runtime_error("Element amounts must be finite and nonnegative; positive amounts must be >= 1e-12 mol");
        if (b > 0) model.active_elements.push_back(static_cast<int>(e));
        model.scale = std::max(model.scale, b);
    }
    if (model.active_elements.empty() && fixed.empty()) throw std::runtime_error("Element balance is empty");
    std::set<std::string> seen;
    for (const auto& name : req.candidates) {
        checkpoint(req.budget);
        if (!seen.insert(name).second) throw std::runtime_error("Duplicate candidate: " + name);
        const Species& s = find_species_with_budget(data, name,req.budget);
        if(s.charge && !req.ionized)throw std::runtime_error("Charged candidate requires ionized model: "+name);
        if(s.charge && s.condensed)throw std::runtime_error("Charged condensed phases are unsupported: "+name);
        bool incompatible = false;
        bool has_atoms = false;
        for (size_t e = 0; e < element_count; ++e) {
            if (!std::isfinite(s.atoms[e]) || s.atoms[e] < 0) throw std::runtime_error("Invalid species composition: " + name);
            if (s.atoms[e] > 0) has_atoms = true;
            if (req.element_moles[e] == 0 && s.atoms[e] > 0) incompatible = true;
        }
        if (!has_atoms && !(req.ionized && name=="e-" && s.charge==-1 && !s.condensed)) throw std::runtime_error("Species has no element composition: " + name);
        if(name=="e-" && (has_atoms || s.charge!=-1 || s.condensed))throw std::runtime_error("Invalid electron record");
        if (incompatible) continue;
        const double g = nasa_properties(s, req.temperature_K).g_rt;
        if (s.condensed) { model.solids.push_back(&s); model.solid_g.push_back(g); }
        else { model.gases.push_back(&s); model.gas_g.push_back(g); }
    }
    if(model.active_elements.empty()) {
        if(req.ionized && (!fixed_positive_charge || (!fixed_electron && model.gases.empty())))
            throw std::runtime_error("Ionized model requires electron and both signs of charge");
        return specified_mixture(full_req,data,fixed,fixed_net_charge,model,max_iterations);
    }
    std::vector<const Species*> zero_ions;
    if(req.ionized) {
        bool positive=false,negative=false,electron=fixed_electron;
        for(const auto* gas:model.gases) {positive|=gas->charge>0;negative|=gas->charge<0;electron|=gas->name=="e-" && gas->charge==-1;}
        if((!positive && !fixed_positive_charge) || (!negative && !fixed_negative_charge) || !electron)
            throw std::runtime_error("Ionized model requires electron and both signs of charge");
        if((fixed_net_charge>0 && !negative) || (fixed_net_charge<0 && !positive))
            throw std::runtime_error("Fixed ions do not balance and no opposite free charge carriers remain");
        // If the fixed ions cancel exactly, any unopposed free ions must
        // be zero. Keep them in the report but omit the redundant equation
        // from the free equilibrium. Never round a trace charge to zero.
        if(!fixed_net_charge && (!positive || !negative)) {
            std::size_t kept=0;
            for(std::size_t i=0;i<model.gases.size();++i) {
                if(model.gases[i]->charge)zero_ions.push_back(model.gases[i]);
                else {
                    model.gases[kept]=model.gases[i];
                    model.gas_g[kept++]=model.gas_g[i];
                }
            }
            model.gases.resize(kept);
            model.gas_g.resize(kept);
            req.ionized=false;
        }
    }
    if(fixed_gas_moles>0 && !model.solids.empty() &&
       (model.gases.empty() || (model.gases.size()==1 && model.gases.front()->name=="e-"))) {
        return specified_mixture(full_req,data,fixed,fixed_net_charge,model,max_iterations,zero_ions);
    }
    if(model.solids.empty() && (retry==Retry::ternary || retry==Retry::phase_seed || retry==Retry::trace_phase ||
                                retry==Retry::projected || retry==Retry::vapor_projection))
        throw TPNumericalError("No solid phase for saturation");
    const bool singly_charged=std::all_of(model.gases.begin(),model.gases.end(),
        [](const Species* s){return s->charge>=-1 && s->charge<=1;});
    const auto zero_phases=remove_forced_zeros(model);
    const auto restore_zeros=[&](Result& result) {
        for(const auto* phase:zero_phases)result.amounts.push_back({phase->name,phase->condensed,0.});
    };
    if(!req.volume_m3 && req.fixed_species.empty() && !model.solids.empty()) {
        auto condensed=detail::try_condensed_tp(req,model.active_elements,{model.gases,model.gas_g},
                                                {model.solids,model.solid_g},max_iterations);
        if(condensed) {
            restore_zeros(*condensed);
            return std::move(*condensed);
        }
    }
    if (model.gases.empty()) throw std::runtime_error("No compatible gas phase; fully condensed systems are not supported for these inputs");
    if(!fixed.empty() && retry==Retry::none)check_fixed_pair(model,full_req.element_moles);
    // Drop linearly dependent element equations from the Newton system.  All
    // original balances are still checked after solving, so inconsistent
    // dependent balances cannot be accepted as a solution.
    std::vector<Vector> basis;
    std::vector<int> independent;
    for (int element : model.active_elements) {
        checkpoint(req.budget);
        Vector row;
        for (const auto* gas : model.gases) {checkpoint(req.budget);row.push_back(gas->atoms[element]);}
        for (const auto* solid : model.solids) {checkpoint(req.budget);row.push_back(solid->atoms[element]);}
        double original = 0;
        for (double v : row) original += v*v;
        for (const auto& b : basis) {
            double projection = 0;
            for (size_t i = 0; i < row.size(); ++i) projection += row[i]*b[i];
            for (size_t i = 0; i < row.size(); ++i) row[i] -= projection*b[i];
        }
        double length = 0;
        for (double v : row) length += v*v;
        if (length > std::max(1.0, original)*1e-24) {
            length = std::sqrt(length);
            for (double& v : row) v /= length;
            basis.push_back(std::move(row));
            independent.push_back(element);
        }
    }
    if (independent.empty()) throw std::runtime_error("Numerically rank-deficient candidate composition; solution was not established");
    if(req.ionized) {
        Vector row;for(const auto* gas:model.gases)row.push_back(gas->charge);for(const auto* solid:model.solids)row.push_back(solid->charge);
        double original=0;for(double v:row)original+=v*v;
        for(const auto& b:basis) {double projection=0;for(size_t i=0;i<row.size();++i)projection+=row[i]*b[i];for(size_t i=0;i<row.size();++i)row[i]-=projection*b[i];}
        double length=0;for(double v:row)length+=v*v;
        if(length<=std::max(1.0,original)*1e-24) {
            if(!fixed_electron || !detail::redundant_charge(full_req,model.active_elements,independent.size(),
                                                            model.gases,model.solids,fixed,fixed_net_charge))
                throw std::runtime_error("Charge balance is inconsistent with element balances or could not be verified");
            // Only the Newton row is redundant. Keep all charged species
            // and verify their amounts against the original ionized request.
            req.ionized=false;
        }
    }
    // Partial FIX needs every free element in the projection. Dropping
    // a dependent row could hide an excess smaller than the bulk feed.
    const bool full_rank=independent.size()==model.active_elements.size();
    if(balance_phases && (shared_fixed_atoms || vapor_seed) &&
       (independent.size()<3 || !full_rank))
        throw TPNumericalError("Independent phase balances required");
    model.active_elements = std::move(independent);
    const size_t m = model.active_elements.size();
    // A pure gas carrier for every element makes the gas-only balances
    // feasible. Without them the condensed phase may be essential.
    const bool molecular_vapor=retry==Retry::molecular_vapor;
    const bool retry_vapor=retry==Retry::gas_first || molecular_vapor;
    const bool excluded_vapor=retry==Retry::mixed_carrier && full_req.fixed_species.empty();
    // Even with a pure carrier for each element, only a mixed gas may
    // be abundant. A prescribed solid leaves the same binary gas problem
    // on the residual inventory. Fixed gas and charge change its equations.
    const bool binary_vapor=retry==Retry::mixed_carrier && req.volume_m3 && full_rank && m==2 &&
        model.solids.empty() && !fixed_gas_moles && !fixed_positive_charge && !fixed_negative_charge;
    bool can_try_gas_only = retry_vapor ? (!model.solids.empty() || (req.ionized && m>=3 && singly_charged))
                                        : excluded_vapor || model.solids.size()==1;
    for (size_t e=0; can_try_gas_only && e<element_count; ++e) {
        if (req.element_moles[e] == 0) continue;
        bool carrier = false;
        for (const auto* gas : model.gases) {
            checkpoint(req.budget);
            if(gas->charge || gas->atoms[e]<=0)continue;
            bool pure = true;
            for (size_t j=0; j<element_count; ++j)
                if (j!=e && gas->atoms[j]>0) { pure=false; break; }
            if (pure) { carrier=true; break; }
        }
        if (!carrier) can_try_gas_only=false;
    }
    // When CO2 and H2O could carry all C and H, start with the gases.
    // This preserves the trace balances of nearly pure CO2. The stability
    // check below still tests the condensed phase and can activate it.
    const auto carbon_index=*element_index("C");
    ElementVector pure_carbon{};
    pure_carbon[carbon_index]=1;
    const double carbon=req.element_moles[carbon_index];
    const double oxygen=req.element_moles[*element_index("O")];
    const double hydrogen=req.element_moles[*element_index("H")];
    if(retry_vapor && !can_try_gas_only)throw TPNumericalError("No independent gas carriers for vapor trial");
    if(excluded_vapor && can_try_gas_only && !binary_vapor)throw TPNumericalError("All pure neutral carriers are available");
    const bool carbon_phase=can_try_gas_only && model.solids.size()==1 && full_req.fixed_species.empty() &&
        carbon>0 && model.solids.front()->atoms==pure_carbon;
    // With just one independent balance left, a molecular gas can
    // carry the entire feed. Starting on its condensate at fixed P
    // gives a singular system if the vapor is stable. The usual KKT
    // check still tests each solid before accepting a gas-only state.
    const bool single_balance_vapor=req.allow_forced_zeros && !full_rank && m==1 &&
        !req.ionized && fixed.empty() && !model.solids.empty() && retry==Retry::none;
    const bool gas_first=retry_vapor || single_balance_vapor || (carbon_phase &&
        (oxygen>=(2*carbon+hydrogen/2)*(1-16*std::numeric_limits<double>::epsilon()) ||
         (req.ionized && m==1 && !req.volume_m3)));
    // Fit initial element potentials to comparable gas weights (least squares).
    Matrix normal(m, Vector(m, 0));
    Vector right(m, 0);
    const double estimated_log_pressure=req.volume_m3
        ? std::log(model.scale)+std::log(gas_constant)+std::log(req.temperature_K)-std::log(*req.volume_m3)
        : std::log(req.pressure_Pa);
    const double goal = estimated_log_pressure - std::log(standard_pressure)
                        - std::log(static_cast<double>(model.gases.size()));
    for (size_t s = 0; s < model.gases.size(); ++s) {
        checkpoint(req.budget);
        for (size_t i = 0; i < m; ++i) {
            double ai = model.gases[s]->atoms[model.active_elements[i]];
            right[i] += ai*(model.gas_g[s] + goal);
            for (size_t j = 0; j < m; ++j)
                normal[i][j] += ai*model.gases[s]->atoms[model.active_elements[j]];
        }
    }
    for (size_t s = 0; !gas_first && s < model.solids.size(); ++s) {
        checkpoint(req.budget);
        for (size_t i = 0; i < m; ++i) {
            const double ai = model.solids[s]->atoms[model.active_elements[i]];
            right[i] += ai*model.solid_g[s];
            for (size_t j = 0; j < m; ++j)
                normal[i][j] += ai*model.solids[s]->atoms[model.active_elements[j]];
        }
    }
    Vector x = linear_solve(normal, right,req.budget);
    x.push_back(std::log(model.scale));
    if(req.ionized)x.push_back(0);
    const bool crossing=retry==Retry::cross_a || retry==Retry::cross_b;
    const bool reverse=retry==Retry::other_exchange || retry==Retry::other_seed || retry==Retry::cross_b;
    const bool project_exchange=retry==Retry::exchange || retry==Retry::phase_seed || retry==Retry::paired_seed || reverse || crossing;
    const auto exchange=project_exchange ? halide_exchange(model,reverse) : std::nullopt;
    if((retry==Retry::exchange || reverse || crossing) && !exchange)throw TPNumericalError("No halide exchange balance");
    if((reverse || crossing) && !exchange->total)throw TPNumericalError("No second salt");
    // Use this same salt for the first row even if its vapor was
    // excluded. Its balance contains no oxygen, so replacing the oxygen
    // row by the combined balance always preserves independence.
    const bool mixed_carrier=retry==Retry::mixed_carrier || retry==Retry::fixed_projection;
    const bool fixed_pair=mixed_carrier && fixed_gas_moles>0 && m==2;
    const auto pair_mode=fixed_pair ? PairMode::fixed_vapor :
                    retry==Retry::vapor_projection ? PairMode::vapor_projection : PairMode::standard;
    auto pair=balance_phases || retry==Retry::trace_phase || (exchange && !exchange->salt) ? std::nullopt :
              paired_phase(model,req.element_moles,pair_mode,exchange ? exchange->salt : nullptr);
    // A molecular gas can bind almost the entire feed even when no
    // condensed form of that molecule exists (e.g. NbBr5). On the
    // final gas-first retry, cancel the matching gas using its own formula.
    if(molecular_vapor) {
        if(model.solids.empty() || (pair && pair->target==0))
            throw TPNumericalError("No additional molecular vapor balance");
        if(!pair)for(const auto* gas:model.gases) {
            checkpoint(req.budget);
            if(gas->charge)continue;
            pair=paired_phase(model,req.element_moles,PairMode::standard,gas);
            if(pair)break;
        }
        if(!pair)throw TPNumericalError("No matching molecular vapor");
    }
    // A prescribed compound is absent from the free catalog. Its
    // formula still cancels the corresponding vapor and clusters
    // together, leaving the excess and the dissociation products.
    bool compound_balance=false;
    if(!pair && retry==Retry::mixed_carrier)for(const auto& item:fixed) {
        checkpoint(req.budget);
        const auto* compound=item.first;
        if(compound->charge || std::count_if(compound->atoms.begin(),compound->atoms.end(),
                                             [](double n){return n>0;})!=2)continue;
        pair=paired_phase(model,req.element_moles,PairMode::fixed_compound,compound);
        if(pair) {compound_balance=true;break;}
    }
    // A prescribed carrier can leave a binary feed bound almost entirely
    // in one gas (steam or CO2), with no corresponding solid to project on.
    // Cancel the stoichiometric molecule in the relative trace balance.
    if(fixed_pair && !shared_fixed_atoms && !pair)for(const auto* gas:model.gases) {
        checkpoint(req.budget);
        if(gas->charge)continue;
        auto candidate=paired_phase(model,req.element_moles,PairMode::fixed_vapor,gas);
        if(candidate && candidate->target==0) {
            pair=std::move(candidate);
            compound_balance=true;
            break;
        }
    }
    // Fixed C and O2 can leave nearly all free atoms in CO2. Cancel
    // this molecule only when the unrounded FIX balance agrees.
    if(retry==Retry::fixed_projection) {
        if(!fixed_gas_moles || !shared_fixed_atoms || pair)
            throw TPNumericalError("No additional fixed gas balance");
        for(const auto* gas:model.gases) {
            checkpoint(req.budget);
            if(gas->charge)continue;
            auto candidate=paired_phase(model,req.element_moles,PairMode::fixed_vapor,gas);
            if(!candidate || !detail::reconcile_fixed_feed(*candidate,full_req,model.active_elements,fixed))continue;
            pair=std::move(candidate);
            compound_balance=true;
            break;
        }
        if(!pair)throw TPNumericalError("No matching fixed gas balance");
    }
    if(retry==Retry::vapor_projection && !pair)throw TPNumericalError("No matching vapor and condensed pair");
    // With several independent metal vapors a least-squares seed can
    // suppress one gas entirely before the first phase stability check.
    // Bound the starting potentials without selecting any solid up front.
    const auto unary=[](const Species* s){
        return std::count_if(s->atoms.begin(),s->atoms.end(),[](double n){return n>0;})<=1;
    };
    // Fixed condensates have already been removed from the inventory
    // and do not enter either the gas mole sum or the charge balance.
    const bool independent_vapors=m>1 && !carbon_phase &&
        std::all_of(fixed.begin(),fixed.end(),[](const auto& entry){return entry.first->condensed;}) &&
        !model.solids.empty() && std::all_of(model.solids.begin(),model.solids.end(),unary) &&
        std::all_of(model.gases.begin(),model.gases.end(),unary);
    std::vector<size_t> saturated_salts;
    std::optional<double> third_amount;
    bool unsaturated_seed=false;
    // With only one free element, a dilute fixed carrier can make the
    // saturated pressure equation insensitive to the amount of gas.
    // Retry from the vapor only after the primary phase solve fails.
    const bool unary_vapor=retry==Retry::mixed_carrier && !req.volume_m3 && m==1 &&
        model.solids.size()==1 && can_try_gas_only && !shared_fixed_atoms && fixed_gas_moles>0;
    if(retry==Retry::fixed_neutral || retry==Retry::atomic_ion || mixed_carrier) {
        // A neutral gas FIX or DEL can leave an element carried solely by
        // cations (including clusters) and a possible condensate.
        if(!singly_charged || fixed_positive_charge || fixed_negative_charge ||
           (!mixed_carrier && !req.ionized) || (retry==Retry::fixed_neutral && m!=2))
            throw TPNumericalError("No neutral FIX seed");
        if(retry==Retry::atomic_ion || mixed_carrier) {
            // The seed only estimates the free gas. All condensed
            // candidates still enter the phase stability check.
            // Bounding the scarcer element first can keep both CO and C5
            // in the initial Jacobian of a carbon-rich vapor.
            if(!fixed_gas_moles && !excluded_vapor && !compound_balance && !binary_vapor)
                throw TPNumericalError("No fixed vapor or molecular balance");
            auto seed=retry==Retry::atomic_ion ? atomic_ion_seed(model) :
                bounded_gas_seed(model,unary_vapor ? GasSeed::standard : GasSeed::mixed_carrier);
            if(!seed && mixed_carrier && req.ionized)
                seed=atomic_ion_seed(model,AtomicSeed::clusters);
            if(!seed)throw TPNumericalError("No compatible gas carrier after FIX or DEL");
            x=std::move(*seed);
            unsaturated_seed=true;
        } else if(req.volume_m3 && !fixed_gas_moles && model.solids.empty()) {
            // The prescribed solid has already left the free inventory.
            // Bound gas potentials on the remainder and balance both signs.
            auto bounded=bounded_gas_seed(model,GasSeed::retighten);
            if(!bounded)throw TPNumericalError("No gas seed after condensed FIX");
            x=std::move(*bounded);
        } else if(!req.volume_m3 && fixed_gas_moles>0 && model.solids.size()==1) {
            // The only free carrier of a fixed gas element can be its ion.
            // Try the vapor first, retaining the solid for the stability test.
            unsaturated_seed=true;
        } else throw TPNumericalError("No alternate neutral FIX seed");
    } else if(retry==Retry::fixed_charge) {
        // Equal fixed charges cancel exactly. The free carriers can then
        // start at the usual neutral seed on the remaining inventory.
        if(!singly_charged || (!fixed_positive_charge && !fixed_negative_charge))
            throw TPNumericalError("No fixed charge seed");
        auto bounded=bounded_gas_seed(model,GasSeed::retighten);
        if(!bounded)throw TPNumericalError("No bounded seed for fixed charge");
        x=std::move(*bounded);
        unsaturated_seed=can_try_gas_only;
    } else if((retry==Retry::paired_seed || retry==Retry::other_seed || crossing) && exchange && exchange->total) {
        for(auto* salt:exchange->saturated)
            saturated_salts.push_back(std::find(model.solids.begin(),model.solids.end(),salt)-model.solids.begin());
        auto seed=bounded_gas_seed(model,GasSeed::standard,saturated_salts);
        if(!seed)throw TPNumericalError("No mixed salt seed");
        if(crossing) {
            third_amount=cross_seed(model,saturated_salts,*seed,reverse);
            if(!third_amount)throw TPNumericalError("No exchange seed");
        }
        if(exchange->salt || retry==Retry::other_seed)seed_gas_carrier(model,*seed);
        if(!exchange->salt && retry==Retry::other_seed)center_salt_seed(model,*exchange,*seed);
        x=std::move(*seed);
        if(req.ionized && singly_charged)x.back()-=.5*evaluate(model,{},x).residual.back();
    } else if(retry==Retry::paired_seed) {
        const auto halogen=exchange_halogen(req.element_moles);
        if(!halogen || !pair || pair->target!=0 || !singly_charged || (!req.ionized && !exchange))
            throw TPNumericalError("No paired phase seed");
        for(size_t i=0;i<model.solids.size();++i) {
            checkpoint(req.budget);
            const auto& a=model.solids[i]->atoms;
            if(!a[*halogen] || pair->solid_difference[i]!=0 || !a[model.active_elements[pair->row]])continue;
            if(auto bounded=bounded_gas_seed(model,GasSeed::standard,{i})) {
                saturated_salts.push_back(i);
                x=std::move(*bounded);
                break;
            }
        }
        if(saturated_salts.empty())throw TPNumericalError("No saturated paired phase");
    } else if((pair || exchange || independent_vapors) && singly_charged) {
        if(auto bounded=bounded_gas_seed(model,GasSeed::retighten)) {
            x=std::move(*bounded);
            unsaturated_seed=independent_vapors && can_try_gas_only && solid_residual(model,0,x)>0;
        }
    }
    // With just a monatomic cation and electrons the partial pressures
    // are both P/2. At fixed P an active condensate would require exact
    // saturation, leaving the gas amount undetermined. Start on the gas
    // branch only when forming condensate would raise Gibbs energy.
    if(retry==Retry::none && req.ionized && !req.volume_m3 && full_req.fixed_species.empty() &&
       full_rank && m==1 && model.gases.size()==2 && model.solids.size()==1) {
        if(auto seed=atomic_ion_seed(model);seed && solid_residual(model,0,*seed)>1e-8) {
            x=std::move(*seed);
            unsaturated_seed=true;
        }
    }
    // A very unfavorable cluster can pull the least-squares potential
    // thousands of Newton steps away from the atomic gas. For one neutral
    // element the tightest partial-pressure bound supplies a carrier at
    // the scale of the feed, even when the other gases are traces.
    if(m==1 && !req.ionized && model.solids.empty() && model.gases.size()>1 && fixed.empty()) {
        if(auto bounded=bounded_gas_seed(model))x=std::move(*bounded);
    }
    // This bound applies only to independent single-element vapors.
    // Recheck every condensed phase for stability after the gas solve.
    if(retry==Retry::none && req.ionized && m>=2 && singly_charged && fixed_gas_moles>0 &&
       !fixed_positive_charge && !fixed_negative_charge &&
       std::all_of(model.gases.begin(),model.gases.end(),unary) &&
       std::all_of(model.solids.begin(),model.solids.end(),unary)) {
        if(auto seed=atomic_ion_seed(model,AtomicSeed::limit_carriers)) {
            x=std::move(*seed);
            unsaturated_seed=true;
        }
    }
    const Vector initial_gas_guess = x;
    const bool single_gas_trace=m==1 && req.allow_negligible_traces && model.solids.empty();
    const bool free_ions=req.ionized && (single_gas_trace || (m>=2 && (model.solids.empty() || retry_vapor)) || carbon_phase) &&
        full_req.fixed_species.empty() && singly_charged;
    if(free_ions) {
        const auto mode=carbon_phase && !gas_first ? GasSeed::saturated_carbon : GasSeed::standard;
        if(auto bounded=bounded_gas_seed(model,mode)) {
            // A cold single-element plasma may need thousands of potential
            // steps from zero. Keep the established initial guess whenever
            // the charge-balanced seed has representable carriers.
            if(!single_gas_trace || unresolved_charges(model,evaluate(model,{},*bounded)))
                x=std::move(*bounded);
        }
    }
    std::vector<size_t> phases;
    const size_t phase_start=m+1+(req.ionized?1:0);
    // The gas-only balances may be infeasible even when a condensed phase makes
    // the complete problem feasible (for example carbon-rich CO + graphite).
    // Outside the gas-first case, start the sole condensed phase active,
    // then remove it if its amount is negative and resolve the KKT system.
    const auto maximum_condensate=[&](size_t index) {
        const auto& a=model.solids[index]->atoms;
        double n=std::numeric_limits<double>::infinity();
        for(auto e:model.active_elements)if(a[e])n=std::min(n,req.element_moles[e]/a[e]);
        return n;
    };
    const auto seed_excess_gas=[&] {
        // A tiny stoichiometric excess may be the only gas inventory.
        // Scale its initial amount to the dominant excess carrier.
        double carrier=0;
        for(double d:pair->difference)if(d*pair->target>0)carrier=std::max(carrier,std::abs(d));
        if(carrier>0)x[m]=std::log(std::abs(pair->target))-std::log(carrier);
    };
    if(!saturated_salts.empty()) {
        for(auto index:saturated_salts) {
            double n=maximum_condensate(index);
            if(third_amount && index==saturated_salts.back())n=*third_amount;
            phases.push_back(index);
            x.push_back(n/model.scale);
        }
    } else if(retry==Retry::trace_phase) {
        // If every non-stoichiometric gas carries the same excess (e.g.
        // Cl2 in KCl vapor), the sole phase carrying the opposite excess
        // must be present. Its amount can be far below an ulp of the salt.
        for(const auto* gas:model.gases) {
            checkpoint(req.budget);
            auto candidate=paired_phase(model,req.element_moles,PairMode::one_sided,gas);
            if(!candidate)continue;
            const auto& d=candidate->difference;
            const bool positive=std::any_of(d.begin(),d.end(),[](double value){return value>0;});
            const auto opposite=[positive](double value){return positive ? value<0 : value>0;};
            const auto& solids=candidate->solid_difference;
            const auto it=std::find_if(solids.begin(),solids.end(),opposite);
            if(it==solids.end() || std::any_of(it+1,solids.end(),opposite))continue;
            if(!detail::reconcile_fixed_feed(*candidate,full_req,model.active_elements,fixed))continue;
            phases.push_back(static_cast<size_t>(it-solids.begin()));
            x.push_back(0.);
            pair=std::move(candidate);
            compound_balance=true;
            break;
        }
        if(phases.empty())throw TPNumericalError("No unique condensate balancing the vapor");
    } else if(retry==Retry::required_phase) {
        if(model.solids.size()<2)throw TPNumericalError("No competing condensed phases");
        const auto required=required_condensate(model);
        if(!required)throw TPNumericalError("No mandatory condensate");
        // Change only the initial active set. The stability check below
        // still considers every competing phase.
        phases.push_back(*required);
        x.push_back(0.1);
    } else if (model.solids.size() == 1 && !gas_first && !unsaturated_seed) {
        phases.push_back(0);
        // A mixed carrier such as CN prevents the single-element vapor
        // bound below. Start the active carbon trial at saturation and
        // limit the other free gas by its remaining inventory after FIX.
        // Leave the original gas-only restart and phase tests unchanged.
        if(retry==Retry::none && !req.ionized && !req.volume_m3 && fixed_gas_moles>0 &&
           m==2 && can_try_gas_only && model.solids.front()->atoms==pure_carbon &&
           std::any_of(model.gases.begin(),model.gases.end(),[&](const auto* gas){return !unary(gas);})) {
            if(auto seed=bounded_gas_seed(model,GasSeed::saturated_carbon))x=std::move(*seed);
        }
        x.push_back(0.1);
        // The pure-phase saturation bound also applies to the free vapor
        // after subtracting a fixed amount from the element inventory.
        if (!req.ionized) bound_vapor_seed(model,x);
        if(pair && pair->target!=0 && m==2 && !req.volume_m3)seed_excess_gas();
    }
    if(gas_first || unsaturated_seed)can_try_gas_only=false;
    unsigned iterations = 0;
    bool retried_ion_seed=false;
    bool retry_fixed_solid=!req.ionized && !full_req.fixed_species.empty() &&
                           fixed_gas_moles==0 && model.solids.empty();
    // Keep the alternate gas seed independent of the carbon-saturated
    // H/O solve. The original dilution can exhaust its entire budget.
    const bool saturated_pair=!interior_vapor && free_ions && carbon_phase && !gas_first &&
                              m==3 && hydrogen>0 && oxygen>0;
    if(saturated_pair)seed_saturated_pair(model,x,iterations,max_iterations);
    const bool neutral_fix=!fixed_positive_charge && !fixed_negative_charge;
    const bool common_halogen=full_rank && m>=3 && neutral_fix && singly_charged &&
        (req.ionized || !fixed.empty()) && shared_halogen(model,full_req,fixed);
    if(vapor_seed) {
        if(!singly_charged)throw TPNumericalError("Unsupported vapor charges");
        phases.clear();
        x=initial_gas_guess;
        if(interior_vapor) {
            // Trace balances can alternate between two gas bases. Start
            // inside the feasible bounds from both element orders. Every
            // neutral gas obeys a linear bound on the potentials, so their
            // midpoint obeys the same bounds. Rebalance the ions there.
            auto first=bounded_gas_seed(model,GasSeed::retighten);
            auto second=bounded_gas_seed(model,GasSeed::mixed_carrier);
            if(!first || !second)throw TPNumericalError("No pure gas bounds");
            x=std::move(*first);
            for(size_t j=0;j<m;++j)x[j]=.5*(x[j]+(*second)[j]);
            if(req.ionized)x.back()-=.5*evaluate(model,{},x).residual.back();
        } else if(auto seed=bounded_gas_seed(model,GasSeed::mixed_carrier))x=std::move(*seed);
        else if(req.ionized) {
            if(auto ions=atomic_ion_seed(model,AtomicSeed::clusters))x=std::move(*ions);
        }
    } else if(retry==Retry::phase_seed || balance_phases) {
        const auto mode=common_halogen && req.ionized && balance_phases ? detail::SeedMode::complete_basis :
                        balance_phases ? detail::SeedMode::projected : detail::SeedMode::standard;
        const auto seed=detail::condensed_gas_seed(req,model.active_elements,
            {model.gases,model.gas_g},{model.solids,model.solid_g},max_iterations,mode);
        if(!seed || !singly_charged)throw TPNumericalError("No mixed phase seed");
        iterations=seed->iterations;
        x=seed->potentials;
        // At fixed pressure keep the carrier fraction appreciable in
        // the first trial. Otherwise d(log P)/d(log n_free) nearly vanishes.
        x.push_back(fixed_gas_moles && !req.volume_m3 ?
            std::min(seed->log_gas_moles,std::log(fixed_gas_moles)) : seed->log_gas_moles);
        if(req.ionized) {
            x.push_back(0);
            x.back()=-.5*evaluate(model,{},x).residual.back();
        }
        phases.clear();
        for(const auto& item:seed->solids) {
            phases.push_back(item.first);
            x.push_back(item.second/model.scale);
        }
    }
    const auto restart_gases=[&]() {
        phases.clear();
        can_try_gas_only=false;
        x=initial_gas_guess;
        if(free_ions && (saturated_pair || oxygen==0)) {
            if(auto bounded=bounded_gas_seed(model))x=std::move(*bounded);
        }
    };
    Evaluation state;
    std::optional<double> centered_residual;
    // The automatic catalog may include graphite at zero amount. Allow the
    // same gas refinement while that phase is inactive, retaining the final
    // stability test against every original condensed candidate.
    const bool carbon_oxygen_hydrogen=can_try_gas_only && carbon>0 && hydrogen>0 && oxygen>0;
    const bool refine_gas=model.solids.empty() || gas_first;
    const auto dilution=full_req.fixed_species.empty() && (refine_gas || saturated_pair || (!req.ionized && carbon_oxygen_hydrogen))
        ? centered_dilution(model,retry_vapor) : std::nullopt;
    if(retry_vapor && model.solids.empty() && !dilution)throw TPNumericalError("No coupled pair for vapor trial");
    std::optional<Model> reactive_model;
    if(dilution) {reactive_model.emplace(model);reactive_model->active_elements=dilution->reactive;}
    const bool centered_eligible=(full_req.fixed_species.empty() || binary_vapor) && refine_gas &&
        model.active_elements.size()==2;
    bool three_eligible=(!req.volume_m3 || refine_gas) && !req.ionized &&
        full_req.fixed_species.empty() && model.active_elements.size()==3 && !dilution;
    const std::string phase_hint = model.solids.empty() ? "" :
        "; possible fully condensed state or numerical failure: this model requires a finite gas phase";
    const auto try_three=[&]() {
        if(!three_eligible)return false;
        std::vector<size_t> order(model.gases.size());for(size_t i=0;i<order.size();++i)order[i]=i;
        std::sort(order.begin(),order.end(),[&](size_t a,size_t b){checkpoint(req.budget);return state.fractions[a]>state.fractions[b];});
        const auto limit=std::min<size_t>(order.size(),3);
        for(size_t k=0;k<limit;++k)try {
            const auto balances=centered_three_balances(model,*model.gases[order[k]]);
            Vector trial=x;trial.resize(4);unsigned used=iterations;
            const double residual=solve_centered_three(model,trial,balances,used,max_iterations);
            // Never drop an active phase in favor of an unstable gas.
            // If no phase is active, the refined gas is an intermediate
            // state. The outer stability check must be able to add a phase.
            if(!phases.empty()) {
                for(size_t i=0;i<model.solids.size();++i)
                    if(solid_residual(model,i,trial)<-1e-8)throw TPNumericalError("Centered gas is unstable to a condensed phase");
            }
            const auto checked=evaluate(model,{},trial);
            if(max_abs(checked.residual)>1e-8)throw TPNumericalError("Centered gas full balance failed verification");
            x=std::move(trial);phases.clear();state=checked;iterations=used;
            centered_residual=residual;return true;
        } catch(const TPNumericalError&) {}
        return false;
    };
    const auto try_diluted=[&]() {
        if(!dilution || !phases.empty())return false;
        const auto leading_anchors=[&](const Vector& fractions) {
            std::vector<size_t> order;
            for(size_t i=0;i<model.gases.size();++i) {
                checkpoint(req.budget);
                for(int element:dilution->reactive)if(model.gases[i]->atoms[element]>0) {
                    order.push_back(i);break;
                }
            }
            std::sort(order.begin(),order.end(),[&](size_t a,size_t b){checkpoint(req.budget);return fractions[a]>fractions[b];});
            order.resize(std::min<size_t>(order.size(),3));
            return order;
        };
        auto anchors=dilution->reactive.size()==3?leading_anchors(state.fractions):std::vector<size_t>{0};
        std::vector<bool> attempted(model.gases.size(),false);
        Vector seed=x;
        std::string range_error;
        if(dilution->reactive.size()==3 && max_abs(state.residual)>=1e-11) {
            if(auto bounded=bounded_gas_seed(model)) {
                seed=std::move(*bounded);
                anchors=leading_anchors(evaluate(model,{},seed).fractions);
            }
        }
        while(!anchors.empty() && iterations<max_iterations) {
            const size_t anchor=anchors.front();anchors.erase(anchors.begin());
            if(attempted[anchor])continue;
            attempted[anchor]=true;
            unsigned used=iterations;
            try {
                std::vector<Vector> balances;
                if(dilution->reactive.size()==2)balances.push_back(centered_pair_difference(*reactive_model));
                else {
                    auto three=centered_three_balances(*reactive_model,*model.gases[anchor]);
                    balances.push_back(std::move(three.first));balances.push_back(std::move(three.second));
                }
                if(req.ionized) {
                    Vector charges;charges.reserve(model.gases.size());
                    for(const auto* gas:model.gases)charges.push_back(gas->charge);
                    balances.push_back(std::move(charges));
                }
                Vector trial=seed;
                const double residual=solve_centered_dilution(model,trial,*dilution,balances,used,max_iterations);
                iterations=used;
                const auto checked=evaluate(model,{},trial);
                if(max_abs(checked.residual)>1e-8)throw TPNumericalError("Centered gas full balance failed verification");
                Result candidate{};
                for(size_t i=0;i<model.gases.size();++i) {
                    const double amount=checked.gas_moles*checked.fractions[i];
                    // Do not feed a rounded subnormal into the log balances.
                    // The final state must certify every omitted trace below.
                    const bool trace=req.allow_negligible_traces && gas_trace(checked,i);
                    candidate.amounts.push_back({model.gases[i]->name,false,trace?0.:amount});
                }
                for(const auto* solid:model.solids)candidate.amounts.push_back({solid->name,true,0.0});
                try {
                    verify_centered_balances(model,candidate);
                    if(dilution->reactive.size()==3)verify_centered_three_balances(*reactive_model,candidate);
                } catch(const CalculationCancelled&) {throw;}
                  catch(const std::runtime_error&) {
                    if(range_error.empty())range_error=gas_range_error(model,checked);
                    // An early anchor may become a trace constituent: its two
                    // large sign groups can hide another trace balance. Recenter
                    // on the candidate's actual carriers, without changing b/P/V.
                    // Each anchor is tried once and all attempts share the limit.
                    seed=std::move(trial);
                    if(dilution->reactive.size()==3) {
                        auto next=leading_anchors(checked.fractions);
                        next.insert(next.end(),anchors.begin(),anchors.end());
                        anchors=std::move(next);
                    }
                    continue;
                }
                x=std::move(trial);state=checked;iterations=used;
                centered_residual=residual;return true;
            } catch(const TPNumericalError&) {iterations=used;}
        }
        if(!range_error.empty())throw GasFractionUnderflow(range_error);
        return false;
    };
    // A negative amount at saturation calls for a gas-only trial. The
    // original phase stability check still runs after that trial.
    if(saturated_pair && x.back()<=0)restart_gases();
    const bool independent_feed=!shared_fixed_atoms && neutral_fix;
    const bool mixed_halides=common_halogen || (full_rank && m>=3 && neutral_fix &&
        has_halogen(req.element_moles) && !exchange_halogen(req.element_moles));
    std::set<size_t> released_phases;
    std::optional<detail::PhaseBalances> balances;
    const auto coupled_elements=fixed_pressure_trial ? detail::coupled_phase_elements(req,model.active_elements,
        {model.gases,model.gas_g},{model.solids,model.solid_g}) : std::vector<int>{};
    // With all reactive potentials pinned, estimate the lowest total
    // pressure before the limiting solid is consumed. At that volume
    // add the known amounts of FIX and any monatomic carriers. Their
    // initial partial pressures would overestimate the saturated vapor.
    const auto saturated_pressure=[&](double limiting_moles) {
        double carrier=fixed_gas_moles;
        for(int e:model.active_elements)
            if(std::find(coupled_elements.begin(),coupled_elements.end(),e)==coupled_elements.end())
                carrier+=req.element_moles[e];
        // limiting_moles counts all free gases at the trial fractions.
        const double log_scale=std::log(limiting_moles)-state.log_partition;
        double pressure=std::log(carrier)-log_scale;
        for(size_t j=0;j<model.gases.size();++j) {
            checkpoint(req.budget);
            const auto& gas=*model.gases[j];
            if(!gas.charge && std::any_of(coupled_elements.begin(),coupled_elements.end(),[&](int e){return gas.atoms[e]>0;}))
                pressure=log_add(pressure,gas_log_weight(model,x,j));
        }
        return pressure;
    };
    const auto project_phases=[&](bool eliminate_charge=true) {
        Vector weights;
        for(size_t j=0;j<model.gases.size();++j) {
            checkpoint(req.budget);
            weights.push_back(gas_log_weight(model,x,j));
        }
        auto rows=detail::phase_balances(req,model.active_elements,
            {model.gases,model.gas_g},{model.solids,model.solid_g},phases,weights);
        // Build every Newton target from the original inventory. Rounding
        // each element after FIX separately can invent or erase a trace.
        if(shared_fixed_atoms && full_rank && m>=3 && (balance_phases || mixed_halides)) {
            for(auto* group:{&rows.vapor,&rows.condensed})for(auto& row:*group)
                row.target=detail::fixed_feed_target(row.direction,full_req,model.active_elements,fixed);
        }
        if(common_halogen && req.ionized && eliminate_charge) {
            // Remove the dominant ion from every row using the separate
            // charge balance. No fixed charge enters this projection.
            size_t lead=weights.size();
            for(size_t j=0;j<weights.size();++j)
                if(model.gases[j]->charge && (lead==weights.size() || weights[j]>weights[lead]))lead=j;
            if(lead!=weights.size())for(auto* group:{&rows.vapor,&rows.condensed})for(auto& row:*group) {
                checkpoint(req.budget);
                const double factor=row.difference[lead]*model.gases[lead]->charge;
                for(size_t j=0;j<weights.size();++j)row.difference[j]-=factor*model.gases[j]->charge;
            }
        }
        return rows;
    };
    if(trace_seed && (!full_rank || !singly_charged || phases.size()+2<m || phases.size()>=m ||
       !seed_trace_vapor(model,project_phases(false),x,retry==Retry::trace_condensate?&phases:nullptr)))
        throw TPNumericalError("No compatible trace vapor basis");
    if(retry==Retry::ion_phase_seed && (!phases.empty() || common_halogen)) {
        // A small excess can be the only source of a trace vapor. If
        // all its neutral carriers start too dilute, move along the
        // balance direction until the first can supply the excess.
        // This leaves the seed solids at saturation. Rebalance charge
        // before Newton varies all potentials and phase amounts.
        const auto initial=project_phases();
        for(const auto& row:initial.vapor) {
            if(!row.target || std::abs(row.target)>1e-8*model.scale)continue;
            const double log_scale=evaluate(model,{},x).log_partition-x[m];
            double shift=std::numeric_limits<double>::infinity();
            for(size_t j=0;j<model.gases.size();++j) {
                checkpoint(req.budget);
                const double d=row.difference[j];
                if(model.gases[j]->charge || d*row.target<=0)continue;
                const double deficit=std::log(std::abs(row.target/d))+log_scale-gas_log_weight(model,x,j);
                shift=std::min(shift,deficit/std::abs(d));
            }
            if(common_halogen && !std::isfinite(shift)) {
                // A singly charged pair shares the chemical potential
                // shift. Estimate equal amounts from the geometric mean
                // and stop at the first competing solid's saturation.
                for(size_t j=0;j<model.gases.size();++j)if(model.gases[j]->charge>0)
                for(size_t k=0;k<model.gases.size();++k)if(model.gases[k]->charge<0) {
                    checkpoint(req.budget);
                    const double d=row.difference[j]+row.difference[k];
                    if(d*row.target<=0)continue;
                    const double w=.5*(gas_log_weight(model,x,j)+gas_log_weight(model,x,k));
                    const double deficit=std::log(std::abs(row.target/d))+log_scale-w;
                    shift=std::min(shift,2.*deficit/std::abs(d));
                }
                std::optional<size_t> saturated;
                for(size_t j=0;j<model.solids.size();++j) {
                    checkpoint(req.budget);
                    const double d=row.solid_difference[j];
                    if(d*row.target<=0)continue;
                    const double limit=solid_residual(model,j,x)/std::abs(d);
                    if(limit<shift && std::find(phases.begin(),phases.end(),j)==phases.end()) {
                        shift=limit;saturated=j;
                    }
                }
                if(saturated) {
                    phases.push_back(*saturated);
                    x.push_back(row.target/row.solid_difference[*saturated]/model.scale);
                }
            }
            if(!(shift>0) || !std::isfinite(shift))continue;
            for(size_t j=0;j<m;++j)x[j]+=std::copysign(shift,row.target)*row.direction[j];
            x[m+1]-=.5*evaluate(model,{},x).residual.back();
        }
    }
    if(retry==Retry::saturation || retry==Retry::ternary || retry==Retry::projected) {
        const detail::FixedVapor fixed_vapor{full_req.element_moles,fixed,fixed_gas_moles,fixed_net_charge};
        const auto candidate=retry!=Retry::saturation ?
            detail::ternary_saturation(req,model.active_elements,
                {model.gases,model.gas_g},{model.solids,model.solid_g},max_iterations,retry==Retry::projected) :
            detail::binary_saturation(req,model.active_elements,
            {model.gases,model.gas_g},{model.solids,model.solid_g},max_iterations,fixed.empty()?nullptr:&fixed_vapor);
        if(!candidate)throw TPNumericalError("Saturation could not be established");
        x=candidate->potentials;
        x.push_back(candidate->log_gas_moles);
        if(req.ionized)x.push_back(candidate->charge_potential);
        phases.clear();
        for(const auto& item:candidate->solids) {
            phases.push_back(item.first);
            x.push_back(item.second/model.scale);
        }
        iterations=candidate->iterations;
        state=evaluate(model,phases,x);
        centered_residual=max_abs(state.residual);
        for(double r:state.residual)if(!std::isfinite(r) || std::abs(r)>1e-10)
            throw TPNumericalError("Saturation residual failed verification");
    } else for (;;) {
        checkpoint(req.budget);
        bool converged = false;
        // Avoid losing the trace balances on the first full Newton
        // step. Keep the unprojected solve if the centered trial fails.
        // The interior trial solves the projected equations below directly.
        // Keep the independent final checks on the reactive elements.
        if(free_ions && phases.empty() && dilution && !interior_vapor) {
            if(dilution->reactive.size()==3)state=evaluate(model,phases,x);
            converged=try_diluted();
        }
        if((free_ions || binary_vapor) && phases.empty() && centered_eligible) {
            try {
                centered_residual=solve_centered_pair(model,x,iterations,max_iterations);
                state=evaluate(model,phases,x);
                converged=max_abs(state.residual)<=1e-8;
            } catch(const TPNumericalError&) {}
            if(!converged) { x=initial_gas_guess;centered_residual.reset(); }
        }
        while (!converged && iterations < max_iterations) {
            checkpoint(req.budget);
            // A forced phase may run away to negative amounts before Newton
            // reaches a stationary point. Try the demonstrably feasible
            // gas-only active set once; KKT below still re-adds an unstable
            // condensed phase and checks the full original element balance.
            if (can_try_gas_only && !phases.empty() && x[phase_start] < 0) {
                restart_gases();
            }
            ++iterations;
            if(balance_phases) {
                balances=project_phases();
                if(auto required=balances->required_solid()) {
                    phases.push_back(*required);
                    x.push_back(0.);
                    continue;
                }
            }
            state = evaluate(model, phases, x, pair, exchange,balances?&*balances:nullptr);
            // Above saturation at fixed pressure a phase can be exhausted
            // before a stationary point exists with all seed phases. Release
            // a negative trial amount and recheck its affinity after solving.
            const bool release_trial=release_phase && !mixed_halides &&
                phases.size()+1==m && balances && balances->vapor.size()==1;
            if((retry==Retry::ion_phase_seed || release_trial) && !req.volume_m3 && state.residual[m]>0 && !phases.empty()) {
                const auto least=std::min_element(x.begin()+phase_start,x.end());
                // A scaled trace phase may change sign by roundoff during
                // Newton. Refine it on its own balance before removing it.
                const auto k=least-(x.begin()+phase_start);
                if(*least<(common_halogen ? -std::numeric_limits<double>::epsilon() : 0.) &&
                   (!release_trial || released_phases.insert(phases[k]).second)) {
                    phases.erase(phases.begin()+k);
                    x.erase(least);
                    continue;
                }
            }
            // One vapor balance can remain nearly homogeneous.
            // If exactly one active solid would need a negative amount without
            // vapor, try releasing it once. Keep the exact target in Newton
            // and recheck all solids for stability, including released phases.
            if(interior_vapor && !req.volume_m3 && full_req.fixed_species.empty() &&
               balances && (mixed_halides ?
                m==4 && phases.size()==3 && released_phases.empty() && !balances->determines_vapor() :
                release_trial &&
                std::abs(balances->vapor.front().target)<=64*std::numeric_limits<double>::epsilon()*model.scale)) {
                size_t leave=phases.size(), count=0;
                for(const auto& row:balances->condensed)for(size_t k=0;k<phases.size();++k) {
                    const double a=row.solid_difference[phases[k]];
                    if(a!=0 && row.target/a<0) {leave=k; ++count;}
                }
                // A zero amount marks the entering solid. If its solid-only
                // amount is negative, try increasing vapor until another
                // active solid is exhausted instead of undoing the addition.
                if(release_trial && count==1 && x[phase_start+leave]==0)
                    leave=balances->vapor_bounds(state.fractions,phases).upper.phase_index;
                if(count==1 && x[phase_start+leave]>0 && released_phases.insert(phases[leave]).second) {
                    phases.erase(phases.begin()+static_cast<std::ptrdiff_t>(leave));
                    x.erase(x.begin()+static_cast<std::ptrdiff_t>(phase_start+leave));
                    continue;
                }
            }
            if(balances && !req.volume_m3 && !phases.empty() &&
               ((!fixed_gas_moles && phases.size()==m) ||
                (fixed_pressure_trial && phases.size()==coupled_elements.size()))) {
                const auto bounds=balances->vapor_bounds(state.fractions,phases);
                auto [leave,amount]=bounds.upper;
                // Increasing vapor can immediately undo the addition of
                // the entering solid. On the final retry, decrease vapor
                // to exhaust a different phase, then recheck all affinities.
                const auto [other,lower]=bounds.lower;
                if(retry==Retry::release_per_atom && !mixed_halides && leave+1==phases.size() &&
                   x.back()==0 && lower>0 && lower<amount && other<leave && x[phase_start+other]>0 &&
                   released_phases.insert(phases[other]).second) {
                    leave=other;
                    amount=lower;
                }
                if(!fixed_gas_moles || saturated_pressure(amount)>=std::log(req.pressure_Pa)-std::log(standard_pressure)) {
                    phases.erase(phases.begin()+static_cast<std::ptrdiff_t>(leave));
                    x.erase(x.begin()+static_cast<std::ptrdiff_t>(phase_start+leave));
                    x[m]=std::log(amount);
                    continue;
                }
            }
            const double norm = max_abs(state.residual);
            // A small excess left by FIX can control a mixed vapor.
            // Resolve it before the independent centered balance check.
            const bool tight_balance=(exchange && exchange->total) || mixed_carrier;
            if (norm < (tight_balance ? 2e-13 : 1e-11)) {
                if(balances) {
                    centered_residual=norm;
                    // Each row isolates one solid. Correct them together: a
                    // trace phase may need atoms from a bulk phase, so either
                    // update alone can temporarily violate the full balance.
                    auto updated=x;
                    for(const auto& row:balances->condensed)
                        if(auto change=projected_condensate(model,phases,row,phase_start,x,state))
                            updated[change->index]=change->scaled;
                    auto trial=evaluate(model,phases,updated);
                    if(max_abs(trial.residual)<1e-11) {state=std::move(trial);x=std::move(updated);}
                    else state=evaluate(model,phases,x);
                    if(max_abs(state.residual)>1e-10)throw TPNumericalError("Projected phase full balance failed");
                }
                // The only active solid may itself be a trace product
                // when a stoichiometric gas carries almost the entire feed.
                // Cancel that gas before computing the amount of the solid.
                if(pair && (compound_balance || molecular_vapor || (pair->target==0 &&
                    (full_req.fixed_species.empty() || phases.size()>1 ||
                     (exchange && exchange->salt && !exchange->salt->condensed)))))
                    refine_paired_trace(model,phases,*pair,phase_start,x,state);
                if(exchange && exchange->total) {
                    refine_paired_trace(model,phases,*exchange->total,phase_start,x,state);
                    // A second oxide may contribute only to the smaller
                    // exchange balance, e.g. CuO alongside abundant Cu2O.
                    refine_paired_trace(model,phases,exchange->balance,phase_start,x,state);
                    refine_paired_trace(model,phases,*exchange->total,phase_start,x,state,&exchange->balance);
                }
                if((pair || exchange) && max_abs(evaluate(model,phases,x).residual)>1e-8)
                    throw TPNumericalError("Paired phase full balance failed verification");
                if(dilution && !interior_vapor && phases.empty() && !try_diluted())
                    throw TPNumericalError("Centered diluted gas trace balance could not be verified");
                if(three_eligible && phases.empty()) {
                    std::vector<size_t> order(model.gases.size());for(size_t i=0;i<order.size();++i)order[i]=i;
                    std::sort(order.begin(),order.end(),[&](size_t a,size_t b){checkpoint(req.budget);return state.fractions[a]>state.fractions[b];});
                    bool checked=false;
                    for(size_t k=0;k<std::min<size_t>(order.size(),3);++k)try {
                        const auto gas_balances=centered_three_balances(model,*model.gases[order[k]]);
                        const double residual=max_abs(evaluate_centered_three(model,x,gas_balances).residual);
                        if(residual>=1e-11) {
                            if(!try_three())throw TPNumericalError("Centered gas trace balance failed verification");
                        } else centered_residual=residual;
                        checked=true;break;
                    } catch(const TPNumericalError&) {}
                    if(!checked && !try_three())throw TPNumericalError("Centered three-element trace balance could not be verified");
                }
                if(centered_eligible && phases.empty()) {
                    const auto centered=evaluate_centered(model,x,centered_pair_difference(model));
                    centered_residual=max_abs(centered.residual);
                    if(*centered_residual>=1e-11) {
                        centered_residual=solve_centered_pair(model,x,iterations,max_iterations);
                        state=evaluate(model,phases,x);
                        if(max_abs(state.residual)>1e-8)throw TPNumericalError("Centered gas full balance failed verification");
                    }
                }
                converged = true; break;
            }
            Vector rhs = state.residual;
            for (double& value : rhs) value = -value;
            Vector step;
            try { step = linear_solve(state.jacobian, rhs,req.budget); }
            catch(const std::runtime_error& e) {
                // Retry a singular initial phase system only for mixtures
                // eligible for the gas refinement above. Other systems retain
                // their own fallback. Phase stability is checked afterwards.
                if(dilution && can_try_gas_only && !phases.empty() && dynamic_cast<const SingularMatrix*>(&e)) {
                    if(auto bounded=bounded_gas_seed(model)) {
                        phases.clear(); x=std::move(*bounded); can_try_gas_only=false;
                        continue;
                    }
                }
                if(try_diluted()){converged=true;break;}
                if(try_three()){converged=true;break;}
                // A fixed solid leaves a gas problem on the residual inventory.
                // Very different gas fits can suppress a whole element in the
                // initial Jacobian. Retry once with bounds from that inventory.
                if(retry_fixed_solid && dynamic_cast<const SingularMatrix*>(&e)) {
                    retry_fixed_solid=false;
                    if(auto bounded=bounded_gas_seed(model)) {
                        x=std::move(*bounded);
                        continue;
                    }
                }
                // Trace ions can make the first Jacobian singular. Neutral
                // fixed amounts change the free inventory but leave the
                // positive and negative charge sums free to balance.
                const bool free_charge=model.solids.empty() && !fixed_positive_charge && !fixed_negative_charge;
                if(!retried_ion_seed && req.ionized && singly_charged &&
                   (phases.empty() || can_try_gas_only) && (full_req.fixed_species.empty() || free_charge) &&
                   dynamic_cast<const SingularMatrix*>(&e)) {
                    retried_ion_seed=true;
                    if(auto bounded=bounded_gas_seed(model,GasSeed::retighten)) {
                        phases.clear();
                        can_try_gas_only=false;
                        x=std::move(*bounded);
                        continue;
                    }
                }
                if(!centered_eligible || !phases.empty()) {
                    if(dynamic_cast<const SingularMatrix*>(&e))throw SingularNewton(std::string(e.what())+phase_hint);
                    throw TPNumericalError(std::string(e.what())+phase_hint);
                }
                centered_residual=solve_centered_pair(model,x,iterations,max_iterations);
                state=evaluate(model,phases,x);
                if(max_abs(state.residual)>1e-8)throw TPNumericalError("Centered gas full balance failed verification");
                converged=true;break;
            }
            bool accepted = false;
            // Element potentials and log(gas moles) are dimensionless.  Each
            // condensed variable is n_phase/max(element_moles), so it too is
            // dimensionless: cap its scaled step, not the physical amount.
            // This prevents a large Newton step collapsing trace species even
            // when the residual norm happens to decrease at that trial point.
            const double max_step = max_abs(step);
            const double start_alpha = max_step > 2.0 ? 2.0/max_step : 1.0;
            if (!std::isfinite(start_alpha) || start_alpha <= 0)
                throw std::runtime_error("Numerical Newton step outside representable range");
            double alpha = start_alpha;
            for (unsigned backtrack = 0; backtrack <= 20 && alpha > 0; ++backtrack, alpha *= 0.5) {
                checkpoint(req.budget);
                Vector candidate = x;
                for (size_t i = 0; i < x.size(); ++i) candidate[i] += alpha*step[i];
                try {
                    Evaluation trial = evaluate(model, phases, candidate, pair, exchange,balances?&*balances:nullptr);
                    if (max_abs(trial.residual) < norm*(1.0-1e-4*alpha)) {
                        x = std::move(candidate); accepted = true; break;
                    }
                } catch (const std::runtime_error&) {
                    // Out-of-range trial step is rejected; it is never returned as a result.
                }
            }
            if (!accepted) {
                // A forced phase can also make the initial Jacobian so ill
                // conditioned that the capped Newton step cannot lower the
                // residual. Retry the proven-feasible gas-only active set;
                // the KKT phase-stability check below still examines every solid.
                if (can_try_gas_only && !phases.empty()) {
                    restart_gases();
                    continue;
                }
                if(try_diluted()){converged=true;break;}
                if(try_three()){converged=true;break;}
                if(centered_eligible && phases.empty()) {
                    x=initial_gas_guess;
                    centered_residual=solve_centered_pair(model,x,iterations,max_iterations);
                    state=evaluate(model,phases,x);
                    if(max_abs(state.residual)>1e-8)throw TPNumericalError("Centered gas full balance failed verification");
                    converged=true;break;
                }
                throw TPPhaseSearchError(TPPhaseSearchError::Kind::stalled,
                                         "Equilibrium Newton iteration failed to decrease residual"+phase_hint);
            }
        }
        if (!converged) throw NewtonLimit("Equilibrium did not converge within " +
                                                std::to_string(max_iterations) + " iterations"+phase_hint);
        bool removed = false;
        for (size_t k = 0; k < phases.size(); ++k) {
            checkpoint(req.budget);
            // Strictly positive condensed amounts are active; zero is inactive.
            if (x[phase_start+k] <= 0) {
                phases.erase(phases.begin()+static_cast<std::ptrdiff_t>(k));
                x.erase(x.begin()+static_cast<std::ptrdiff_t>(phase_start+k));
                removed = true; break;
            }
        }
        if (removed) continue;
        // A small affinity violation can change phase amounts materially,
        // especially when a trace gas controls saturation. Keep the phase
        // decision tighter than the overall reporting tolerance, and do not
        // claim a unique state inside the numerical uncertainty band.
        constexpr double phase_affinity_margin = 1e-10;
        size_t add = model.solids.size();
        double most_negative = -phase_affinity_margin;
        bool phase_indeterminate = false;
        for (size_t i = 0; i < model.solids.size(); ++i) {
            checkpoint(req.budget);
            if (std::find(phases.begin(), phases.end(), i) != phases.end()) continue;
            const double r = solid_residual(model, i, x);
            if (r < -phase_affinity_margin) {
                double rank=r;
                if(retry==Retry::release_per_atom) {
                    // Choose the most favorable affinity per atom. Use the
                    // original residual above for eligibility and stability.
                    double atoms=0.;
                    for(auto e:model.active_elements)atoms+=model.solids[i]->atoms[e];
                    if(atoms>0)rank/=atoms;
                }
                if(add==model.solids.size() || rank < most_negative) { most_negative = rank; add = i; }
            }
            if (std::abs(r) <= phase_affinity_margin) phase_indeterminate = true;
        }
        if (add == model.solids.size()) {
            if (phase_indeterminate)
                throw TPPhaseSearchError(TPPhaseSearchError::Kind::condensed_stability,
                                         "Condensed phase stability is numerically indeterminate");
            break;
        }
        centered_residual.reset();
        if(balances && balances->exchange(add,phases,x,phase_start))continue;
        if(unary_vapor) {
            // At saturation the free gas can be many orders of magnitude
            // smaller than the feed. Bound the seed by the free inventory.
            x[m]=std::log(std::min(model.scale,fixed_gas_moles));
            x.push_back(maximum_condensate(add)/model.scale);
        } else if(fixed_pair && pair && !req.volume_m3 && phases.empty() && pair->solid_difference[add]==0) {
            // At saturation the gas can shrink by many orders of
            // magnitude. Start from the excess or, for exact ratios,
            // the prescribed vapor. Retain all gases in the solve.
            if(pair->target!=0)seed_excess_gas();
            else x[m]=std::log(fixed_gas_moles);
            x.push_back(maximum_condensate(add)/model.scale);
        } else x.push_back(0.0);
        phases.push_back(add);
    }
    // Even a converged primary iteration can hide a trace excess in
    // cancellation between several bulk phases. In a mixture of two
    // halides, even the gas alone can contain both bulk salts.
    // Saturated ternary phases may leave only a rounding-scale vapor.
    // Check its sensitivity to pressure in the projected system.
    const bool trace_vapor=retry==Retry::ternary && m==3 && !req.volume_m3 && !phases.empty();
    if(!balances && (trace_vapor || mixed_halides || (independent_feed && m>=4 && phases.size()>=2))) {
        // Fractional formula units cannot be eliminated in integer arithmetic.
        const auto integral=[&](const Species* species) {
            checkpoint(req.budget);
            for(int e:model.active_elements)
                if(std::trunc(species->atoms[e])!=species->atoms[e])return false;
            return true;
        };
        if(std::all_of(model.gases.begin(),model.gases.end(),integral) &&
           std::all_of(model.solids.begin(),model.solids.end(),integral))balances=project_phases();
    }
    if(trace_vapor && !balances)throw TPNumericalError("Trace vapor requires independent phase balances");
    if(balances && !req.volume_m3 && !phases.empty()) {
        // At saturation the pressure can be independent of the amount of
        // gas. Check both the exact span and the sensitivity of log(n_g)
        // to a rounding error in log(P) before accepting the new trial.
        // A fixed carrier also determines the amount of free vapor via
        // P_free/P = n_free/(n_free+n_fixed), even for a stoichiometric feed.
        if(!fixed_gas_moles && !balances->determines_vapor())throw TPNumericalError("Indeterminate amount of saturated vapor");
        auto projected=evaluate(model,phases,x,std::nullopt,std::nullopt,&*balances);
        // A small residual can still move log(n_g) appreciably near
        // saturation. Check the remaining correction as well as one ulp.
        if(trace_vapor || mixed_halides || (balance_phases && shared_fixed_atoms)) {
            const auto correction=linear_solve(projected.jacobian,projected.residual,req.budget);
            if(std::abs(correction[m])>1e-8)throw TPNumericalError("Unresolved saturated vapor amount");
        }
        Vector rhs(x.size());
        // The pressure equation subtracts two logarithms whose individual
        // rounding errors can exceed that of log(P/P0) near P0.
        const double magnitude=std::max({std::abs(projected.log_partition),std::abs(std::log(req.pressure_Pa)),
                                         std::log(standard_pressure)});
        rhs[m]=std::numeric_limits<double>::epsilon()*magnitude;
        const auto delta=linear_solve(std::move(projected.jacobian),std::move(rhs),req.budget);
        if(std::abs(delta[m])>1e-8)throw TPNumericalError("Indeterminate amount of saturated vapor");
    }
    const double total_gas=state.gas_moles+fixed_gas_moles;
    // A saturated vapor can be smaller than half an ulp of the fixed gas.
    // Its moles and log partial pressures still come from the separate free
    // gas state. Projected phases also check trace balances independently
    // when a neutral carrier shares no elements with the remaining mixture.
    const bool rounded_free_gas=fixed_gas_moles>0 && total_gas==fixed_gas_moles;
    if(!std::isfinite(total_gas) || total_gas<=0 ||
       (fixed_gas_moles>0 && total_gas==state.gas_moles) ||
       (rounded_free_gas && (!req.allow_negligible_traces || !(state.gas_moles>0))))
        throw std::runtime_error("Total gas amount cannot be represented");
    const double solved_pressure=mixture_pressure(req,total_gas);
    Result result{req.temperature_K, solved_pressure, {}, {}, 0.0, iterations, {}};
    result.input_element_moles = full_req.element_moles;
    result.ionized=full_req.ionized;
    const double free_fraction=model.fixed_gas_moles>0 ? std::log(state.gas_moles)-std::log(total_gas) : 0.;
    const double lp=std::log(solved_pressure)-std::log(standard_pressure)+free_fraction;
    const double mixture_moles=rounded_free_gas || (fixed_gas_moles && independent_feed) ? total_gas : 0.;
    const auto range_error=gas_range_error(model,state,mixture_moles);
    if(!range_error.empty()) {
        if(!req.allow_negligible_traces)throw GasFractionUnderflow(range_error);
        if(rounded_free_gas) {
            // With a shared FIX, each active solid must be pinned by
            // an independent balance. A projected solve can also use
            // vapor rows checked on the actual amounts below.
            const bool projected_vapor=balances && (balance_phases || mixed_halides) &&
                m>=3 && full_rank && !phases.empty();
            if(!independent_feed && (!neutral_fix || m<2 ||
                                     (!projected_vapor && phases.size()!=m)))
                throw GasFractionUnderflow(range_error);
            if(!balances)balances=project_phases();
            if(!independent_feed) {
                if(balances->condensed.size()!=phases.size() ||
                   balances->vapor.size()+balances->condensed.size()!=m)
                    throw GasFractionUnderflow(range_error);
                for(size_t j=0;j<phases.size();++j)
                    if(!(x[phase_start+j]>0))throw GasFractionUnderflow(range_error);
                for(auto* group:{&balances->vapor,&balances->condensed})for(auto& row:*group)
                    if(!detail::reconcile_fixed_feed(row,full_req,model.active_elements,fixed))
                        throw GasFractionUnderflow(range_error);
            }
        }
    }
    // evaluate() balances the two charge groups in logarithms, before
    // exponentiation can erase either of them from the reported fractions.
    const bool all_charge_traces=req.ionized && !range_error.empty() && fixed.empty() && model.solids.empty() &&
        std::abs(state.residual[m+1])<=1e-9 && unresolved_charges(model,state);
    for (size_t s = 0; s < model.gases.size(); ++s) {
        const double amount=state.gas_moles*state.fractions[s];
        const bool trace=gas_trace(state,s,mixture_moles);
        const double log_fraction=trace ? gas_log_weight(model,x,s)-state.log_partition : 0.;
        // For a shared FIX, require both the elemental and charge-eliminated
        // projections before relying on charged trace carriers.
        if(!std::isfinite(amount) || (trace && !negligible_trace(model,state,s,log_fraction,lp,all_charge_traces,
                                             mixture_moles,independent_feed || (common_halogen && balances))))
            throw GasFractionUnderflow(range_error);
        result.amounts.push_back({model.gases[s]->name, false, trace?0.:amount, model.gases[s]->charge,0,trace,
                                  trace ? std::log(state.gas_moles)+log_fraction : 0.});
    }
    for (size_t i = 0; i < model.solids.size(); ++i) {
        const auto it = std::find(phases.begin(), phases.end(), i);
        const double n = it == phases.end() ? 0.0 : model.scale*x[phase_start+static_cast<size_t>(it-phases.begin())];
        result.amounts.push_back({model.solids[i]->name, true, n});
        const double r = solid_residual(model, i, x);
        if(it==phases.end())result.amounts.back().inactive_phase_margin_rt=r;
        result.max_kkt_residual = std::max(result.max_kkt_residual,
            it == phases.end() ? std::max(0.0, -r) : std::abs(r));
    }
    for(const auto& item:fixed)
        result.amounts.push_back({item.first->name,item.first->condensed,item.second,item.first->charge});
    for(const auto* ion:zero_ions)
        result.amounts.push_back({ion->name,false,0.,ion->charge});
    result.max_kkt_residual = std::max(result.max_kkt_residual, std::abs(state.residual[m]));
    if(centered_residual)result.max_kkt_residual=std::max(result.max_kkt_residual,*centered_residual);
    if(centered_residual || !range_error.empty() || rounded_free_gas) {
        for(size_t i=0;i<model.gases.size();++i) {
            const double log_fraction=result.amounts[i].trace ? gas_log_weight(model,x,i)-state.log_partition
                                                              : std::log(state.fractions[i]);
            double residual=model.gas_g[i]+log_fraction+lp;
            for(size_t j=0;j<m;++j)residual-=model.gases[i]->atoms[model.active_elements[j]]*x[j];
            if(req.ionized)residual-=model.gases[i]->charge*x[m+1];
            if(!std::isfinite(residual))throw TPNumericalError("Centered gas stationarity is unrepresentable");
            result.max_kkt_residual=std::max(result.max_kkt_residual,std::abs(residual));
        }
    }
    if(result.ionized) {
        double positive=0,negative=0;
        for(const auto& amount:result.amounts) {const double q=amount.moles*amount.charge;if(q>0)positive+=q;else negative-=q;}
        if(all_charge_traces) {
            if(!detail::balanced_charge_traces(result.amounts))throw GasFractionUnderflow(range_error);
        } else if(!std::isfinite(positive)||!std::isfinite(negative)||positive<=0||negative<=0)
            throw std::runtime_error("Charge balance outside numerical range");
        result.charge_residual_mol=full_req.fixed_species.empty() ? positive-negative :
            detail::FixedChargeGroup::residual(result.amounts);
        if(std::abs(result.charge_residual_mol)>1e-9*std::max(positive,negative))throw std::runtime_error("Charge balance failed verification");
        if(req.ionized)result.max_kkt_residual=std::max(result.max_kkt_residual,std::abs(state.residual[phase_start-1]));
        if(fixed_positive_charge || fixed_negative_charge)
            detail::verify_remaining_charge(result.amounts,full_req.fixed_species);
    }
    verify_elements(full_req,data,result);
    // Independent relative checks expose small missing elemental contributions
    // even when a dominant species makes each absolute residual look tiny.
    // Fixed amounts were already subtracted from model.req.element_moles;
    // result's fixed entries are deliberately excluded from this free balance.
    // A small condensate can be the residual of two large terms. A
    // relative test of those terms alone cannot validate its amount.
    if(balances)for(const auto& row:balances->condensed) {
        const auto estimate=projected_condensate(model,phases,row,phase_start,x,state);
        if(estimate && (estimate->scaled<0 ||
           std::abs(x[estimate->index]-estimate->scaled)>estimate->uncertainty+1e-8*estimate->scaled))
            throw TPNumericalError("Projected condensate amount failed verification");
    }
    if(fixed.size()==1 && (fixed.front().first->charge==1 || fixed.front().first->charge==-1) &&
       fixed_net_charge!=0 && !phases.empty())
        verify_centered_balances(model,result,paired_phase(model,full_req.element_moles,PairMode::standard,nullptr,fixed.front().first));
    else if(common_halogen && req.ionized && balances) {
        // Check the unmodified element balances too. Eliminating a large
        // ion can change the relative scale of a small residual.
        const auto elemental=project_phases(false);
        verify_centered_balances(model,result,pair,&*balances,&elemental);
    } else verify_centered_balances(model,result,pair,balances?&*balances:nullptr);
    if((retry==Retry::ternary || retry==Retry::phase_seed || (interior_vapor && !dilution)) && m>3) {
        const auto coupled=detail::coupled_phase_elements(req,model.active_elements,
            {model.gases,model.gas_g},{model.solids,model.solid_g});
        if(coupled.size()==3) {
            Model projected=model;
            projected.active_elements=coupled;
            verify_centered_three_balances(projected,result);
        }
    } else if(retry==Retry::ternary || retry==Retry::vapor_projection || three_eligible || (interior_vapor && m==3)) {
        // A gas-only reduction may have discarded an element which also
        // participates in a solid. Check the full three-element system.
        verify_centered_three_balances(model,result);
    } else if(dilution && dilution->reactive.size()==3 && (phases.empty() || m==3))
        verify_centered_three_balances(*reactive_model,result);
    if (result.max_kkt_residual > 1e-8) throw std::runtime_error("Phase stability failed verification");

    // Frozen composition: all properties are extensive for the input amounts.
    // Gas entropy includes mixing and the pressure correction to p° = 1 bar;
    // pure condensed phases use their standard-state data with negligible volume.
    const double log_pressure = std::log(result.pressure_Pa) - std::log(standard_pressure);
    const double free_gas_log_fraction=std::log(state.gas_moles)-std::log(total_gas);
    for (size_t s = 0; s < model.gases.size(); ++s) {
        checkpoint(req.budget);
        const double n = result.amounts[s].moles;
        if (n == 0) continue; // lim n*log(n) = 0
        const auto p = nasa_properties(*model.gases[s], req.temperature_K);
        result.properties.enthalpy_J += n*p.h_J_mol;
        result.properties.entropy_J_per_K += n*(p.s_J_mol_K - gas_constant*
                                                (std::log(state.fractions[s])+free_gas_log_fraction+log_pressure));
        result.properties.frozen_heat_capacity_J_per_K += n*p.cp_J_mol_K;
    }
    for (size_t s = 0; s < model.solids.size(); ++s) {
        checkpoint(req.budget);
        const double n = result.amounts[model.gases.size()+s].moles;
        if (n == 0) continue;
        const auto p = nasa_properties(*model.solids[s], req.temperature_K);
        result.properties.enthalpy_J += n*p.h_J_mol;
        result.properties.entropy_J_per_K += n*p.s_J_mol_K;
        result.properties.frozen_heat_capacity_J_per_K += n*p.cp_J_mol_K;
    }
    finish_mixture(req,fixed,total_gas,log_pressure,result);
    restore_zeros(result);
    return result;
}

std::string json(const Result& result) {
    std::ostringstream out;
    out << std::setprecision(17) << "{\"temperature_K\":" << result.temperature_K
        << ",\"pressure_Pa\":" << result.pressure_Pa << ",\"amount_unit\":\"mol\",\"species\":[";
    for (size_t i = 0; i < result.amounts.size(); ++i) {
        if (i) out << ',';
        const auto& a = result.amounts[i];
        out << "{\"name\":\"" << a.name << "\",\"phase\":\"" << (a.condensed ? "condensed" : "gas")
            << "\",\"amount_mol\":";
        if(a.trace)out<<"null,\"trace\":true";
        else out<<a.moles;
        if(result.ionized)out<<",\"charge\":"<<a.charge;
        if(a.solution_group)out<<",\"solution_group\":\"MX"<<a.solution_group<<'"';
        out << '}';
    }
    out << "],\"element_residuals_mol\":{";
    for (size_t i = 0; i < 4; ++i) {
        if (i) out << ',';
        out << '"' << elements[i] << "\":" << result.element_residuals_mol[i];
    }
    for (size_t i = 4; i < element_count; ++i) {
        if (result.input_element_moles[i] != 0 || result.element_residuals_mol[i] != 0)
            out << ",\"" << element_symbols[i] << "\":" << result.element_residuals_mol[i];
    }
    const auto& p = result.properties;
    out << "},\"properties\":{\"enthalpy_J\":" << p.enthalpy_J
        << ",\"entropy_J_per_K\":" << p.entropy_J_per_K
        << ",\"gibbs_energy_J\":" << p.gibbs_energy_J
        << ",\"frozen_heat_capacity_J_per_K\":" << p.frozen_heat_capacity_J_per_K
        << ",\"ideal_gas_volume_m3\":" << p.ideal_gas_volume_m3;
    if(result.gas_only_condensed_volume_ignored) {
        const double pv=result.pressure_Pa*p.ideal_gas_volume_m3;
        const double u=p.enthalpy_J-pv;
        if(!std::isfinite(pv) || !std::isfinite(u))throw std::runtime_error("Internal energy is not representable");
        out << ",\"internal_energy_J\":" << u;
    }
    out << "}"
        << ",\"max_kkt_residual\":" << result.max_kkt_residual
        << ",\"phase_activity_threshold_mol\":0,\"model\":\""<<(result.ideal_solution_model?"ideal-gas-ideal-solution":"ideal-gas-pure-condensed")<<"\",\"iterations\":" << result.iterations;
    if(result.gas_only_condensed_volume_ignored)out<<",\"volume_model\":\"gas_only_condensed_volume_ignored\"";
    if(result.ionized)out<<",\"ionized\":true,\"charge_residual_mol\":"<<result.charge_residual_mol;
    out << '}';
    return out.str();
}

} // namespace ethermo
