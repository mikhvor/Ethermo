#include "nozzle_saturation.hpp"
#include "nozzle_condensed.hpp"
#include "nozzle_temperature.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <locale>
#include <sstream>
#include <limits>
#include <set>
#include <utility>

namespace ethermo {
namespace {
struct Gas {
    const Species* species;
    double atoms;
    double log_weight{},entropy{};
};
struct Point {
    double temperature,pressure,volume,vapor_entropy_per_atom;
};

double log_sum(double a,double b) {
    return std::max(a,b)+std::log1p(std::exp(-std::abs(a-b)));
}

// At saturation the liquid fixes the element potential. The gas partial
// pressures then depend only on T. Entropy determines how much evaporates.
class SaturationCurve {
    const CalculationBudget* budget;
    const Species* liquid{};
    std::vector<Gas> gases;
    double inventory{};

    // On the upper K2 fit the saturated vapor entropy per mole of K can
    // have a minimum. Liquid can vanish there and reappear farther down
    // the isentrope. Check only the part between the section and chamber.
    void check_liquid_path(double t) {
        const auto dimer=std::find_if(gases.begin(),gases.end(),[](const Gas& gas) {
            return gas.species->name=="K2";
        });
        if(dimer==gases.end())return;
        double lo=std::max(t,dimer->species->intervals.back().minimum_K),hi=ceiling_K;
        if(lo>=hi)return;
        const auto vapor_entropy=[&](double u) {return probe(u).vapor_entropy_per_atom;};
        const double eps=std::numeric_limits<double>::epsilon();
        const double hot=vapor_entropy(hi);
        if(vapor_entropy(std::max(lo,hi-hi*std::sqrt(eps)))>hot+64*eps*std::abs(hot))return;
        // The fit has a single minimum on the rising branch's cold side.
        // These are analytic pressure probes, without any inner V,T solves.
        for(int i=0;i<48;++i) {
            const double a=lo+(hi-lo)/3,b=hi-(hi-lo)/3;
            if(a>=b)break;
            if(vapor_entropy(a)<vapor_entropy(b))hi=b;
            else lo=a;
        }
        if(vapor_entropy(lo+(hi-lo)/2)-entropy/inventory<=64*eps*(scale/inventory))
            throw NozzlePhaseLimit("Сопло. На пути к сечению не подтверждено сохранение жидкого калия.");
    }
public:
    bool vapor_inlet{};
    double floor_K{},ceiling_K{},entropy{},scale{};

    SaturationCurve(const Result* chamber,const Request& q,const std::vector<Species>& data)
        : budget(q.budget) {
        if(budget)budget->checkpoint();
        if(!chamber || !is_nasa_catalog(data) || !q.fixed_species.empty() || chamber->ideal_solution_model ||
           chamber->ionized!=q.ionized || chamber->input_element_moles!=q.element_moles ||
           chamber->amounts.size()!=q.candidates.size())
            throw std::runtime_error("Invalid saturated nozzle chamber or candidates");
        std::size_t element=element_count;
        for(std::size_t i=0;i<element_count;++i)if(q.element_moles[i]!=0) {
            if(element!=element_count)throw std::runtime_error("Saturated nozzle requires a single element");
            element=i;
            inventory=q.element_moles[i];
        }
        ceiling_K=chamber->temperature_K;
        entropy=chamber->properties.entropy_J_per_K;
        scale=std::max(std::abs(entropy),inventory*gas_constant);
        if(!std::isfinite(inventory) || inventory<=0 || !std::isfinite(ceiling_K) || ceiling_K<=0 ||
           !std::isfinite(entropy) || !std::isfinite(scale) || scale<=0)
            throw std::runtime_error("Invalid saturated nozzle inventory or chamber state");
        for(const auto& item:chamber->amounts) {
            if(budget)budget->checkpoint();
            if(std::find(q.candidates.begin(),q.candidates.end(),item.name)==q.candidates.end() ||
               item.solution_group || item.trace || !(item.moles>0 || (item.condensed && item.moles==0)))
                throw std::runtime_error("Saturated nozzle requires the chamber phases and gases");
            const auto& row=find_species(data,item.name);
            if(row.condensed) {
                if(liquid || row.charge || row.atoms[element]!=1 || row.intervals.size()!=1 ||
                   row.name!=std::string(element_symbols[element])+"(L)")
                    throw std::runtime_error("Saturated nozzle requires one pure liquid");
                liquid=&row;
                vapor_inlet=item.moles==0;
                floor_K=row.intervals.front().minimum_K;
            } else {
                if(row.charge<-1 || row.charge>1 || (row.charge && !q.ionized))
                    throw std::runtime_error("Unsupported saturated nozzle gas charge");
                gases.push_back({&row,row.atoms[element]});
            }
        }
        if(!liquid || gases.empty() || !thermo_interval_at(*liquid,ceiling_K))
            throw std::runtime_error("Missing saturated nozzle liquid or vapor");
    }

    Point probe(double t) {
        if(budget)budget->checkpoint();
        if(!std::isfinite(t) || t<floor_K || t>ceiling_K)
            throw NozzlePhaseLimit("Сопло. Температура вне участка насыщения жидкости.");
        const auto phase=nasa_properties(*liquid,t);
        double plus=-std::numeric_limits<double>::infinity(),minus=plus;
        for(auto& gas:gases) {
            const auto prop=nasa_properties(*gas.species,t);
            gas.log_weight=gas.atoms*phase.g_rt-prop.g_rt;
            gas.entropy=prop.s_J_mol_K-gas.atoms*phase.s_J_mol_K;
            if(gas.species->charge>0)plus=log_sum(plus,gas.log_weight);
            if(gas.species->charge<0)minus=log_sum(minus,gas.log_weight);
        }
        // For unit charges, exp(plus + potential) = exp(minus - potential).
        const double potential=plus==minus ? 0 : (minus-plus)/2;
        double pressure=0,entropy_sum=0,atom_sum=0;
        for(const auto& gas:gases) {
            const double log_p=gas.log_weight+gas.species->charge*potential;
            const double p=standard_pressure*std::exp(log_p);
            if(!std::isfinite(p) || p<=0)throw std::runtime_error("Invalid vapor partial pressure");
            pressure+=p;
            entropy_sum+=p*(gas.entropy-gas_constant*log_p);
            atom_sum+=p*gas.atoms;
        }
        if(!std::isfinite(pressure) || !std::isfinite(entropy_sum) || entropy_sum<=0 ||
           !std::isfinite(atom_sum) || atom_sum<=0)
            throw std::runtime_error("Invalid saturation pressure or entropy slope");
        // n_i = p_i V/(RT). Eliminate the liquid amount by atom balance.
        const double factor=(entropy-inventory*phase.s_J_mol_K)/entropy_sum;
        const double volume=factor*gas_constant*t;
        const double vapor_entropy=phase.s_J_mol_K+entropy_sum/atom_sum;
        if(!std::isfinite(volume) || !std::isfinite(vapor_entropy))
            throw std::runtime_error("Invalid saturated nozzle volume or vapor entropy");
        return {t,pressure,volume,vapor_entropy};
    }

    // At fixed pressure the all-vapor entropy on the saturation
    // curve is the upper end of the two-phase interval. A higher
    // target must be sought on the superheated gas branch.
    bool vapor(const Point& point) const {
        return vapor_inlet && point.vapor_entropy_per_atom<=entropy/inventory;
    }

    std::vector<std::string> vapor_names() const {
        std::vector<std::string> names;
        for(const auto& gas:gases)names.push_back(gas.species->name);
        return names;
    }

    // Reintroduce the liquid for the independent V,T solve. A gas-only
    // entropy root is admissible only if the stable composition is dry.
    Result verify_vapor(Request q,const Result& vapor_state,const std::vector<Species>& data) {
        q.temperature_K=vapor_state.temperature_K;
        q.pressure_Pa=0;
        q.volume_m3=vapor_state.properties.ideal_gas_volume_m3;
        auto state=solve(q,data);
        const double target=vapor_state.pressure_Pa;
        if(!std::isfinite(state.pressure_Pa) || std::abs(state.pressure_Pa/target-1)>1e-10 ||
           !std::isfinite(state.properties.entropy_J_per_K) ||
           std::abs(state.properties.entropy_J_per_K-entropy)>1e-10*scale ||
           std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.condensed && (a.moles!=0 || a.trace);}))
            throw NozzlePhaseLimit("Сопло. Не удалось подтвердить газовую фазу до начала конденсации.");
        q.volume_m3.reset();
        q.pressure_Pa=state.pressure_Pa=target;
        verify_condensed_nozzle_equilibrium(state,q,data,budget);
        return state;
    }

    Result verify(Request q,const Point& point,const std::vector<Species>& data,double target=0) {
        // A pressure bracket may extend below the selected section. Only
        // require a positive liquid amount on the actual expansion path.
        if(point.volume<=0 || point.vapor_entropy_per_atom<=entropy/inventory)
            throw NozzlePhaseLimit("Сопло. На изоэнтропе не подтверждено сосуществование жидкости и пара.");
        // For a dry inlet the path verifier localizes condensation
        // and checks continuity on both sides of the onset.
        if(!vapor_inlet)check_liquid_path(point.temperature);
        q.temperature_K=point.temperature;
        q.pressure_Pa=0;
        q.volume_m3=point.volume;
        auto state=solve(q,data);
        if(!std::isfinite(state.pressure_Pa) || std::abs(state.pressure_Pa/point.pressure-1)>1e-10 ||
           (target && std::abs(state.pressure_Pa/target-1)>1e-10) ||
           !std::isfinite(state.properties.entropy_J_per_K) ||
           std::abs(state.properties.entropy_J_per_K-entropy)>1e-11*scale)
            throw std::runtime_error("Saturated nozzle V,T verification failed for pressure or entropy");
        if(std::none_of(state.amounts.begin(),state.amounts.end(),[&](const Amount& a) {
            return a.name==liquid->name && a.moles>0 && !a.trace;
        }))throw NozzlePhaseLimit("Сопло. В расчёте V,T исчезла жидкая фаза.");
        // The flow verifier requires the exact requested pressure. Only
        // pin it after the independent V,T solve reproduced P and S.
        q.volume_m3.reset();
        if(target)state.pressure_Pa=target;
        q.pressure_Pa=state.pressure_Pa;
        verify_condensed_nozzle_equilibrium(state,q,data,budget);
        return state;
    }
};
}

Result NozzleSaturation::at_temperature(const Request& inlet,double t,const std::vector<Species>& data) const {
    SaturationCurve curve(chamber,inlet,data);
    const auto point=curve.probe(t);
    if(!curve.vapor(point))return curve.verify(inlet,point,data);
    // Below saturation pressure the fixed-T entropy increases as
    // pressure decreases. The full V,T check follows the bisection.
    auto gas=inlet;
    gas.candidates=curve.vapor_names();
    gas.temperature_K=t;
    double lo=0,hi=std::min(chamber->pressure_Pa,point.pressure);
    for(int i=0;i<64;++i) {
        gas.pressure_Pa=lo+(hi-lo)/2;
        if(gas.pressure_Pa==lo || gas.pressure_Pa==hi)break;
        const auto trial=solve(gas,data);
        const double ds=trial.properties.entropy_J_per_K-curve.entropy;
        if(std::abs(ds)<1e-12*curve.scale)return curve.verify_vapor(inlet,trial,data);
        if(ds>0)lo=gas.pressure_Pa;else hi=gas.pressure_Pa;
    }
    throw NozzlePhaseLimit("Сопло. Не подтверждено давление пара при заданной энтропии.");
}

PSResult NozzleSaturation::at_pressure(const PSRequest& request,const std::vector<Species>& data) const {
    Request q{0,0,request.element_moles,request.candidates,request.ionized};
    q.budget=request.budget;
    q.fixed_species=request.fixed_species;
    q.allow_negligible_traces=request.allow_negligible_traces;
    q.allow_forced_zeros=request.allow_forced_zeros;
    SaturationCurve curve(chamber,q,data);
    const double target=request.pressure_Pa;
    if(!std::isfinite(target) || target<=0 || target>chamber->pressure_Pa ||
       request.entropy_J_per_K!=curve.entropy || !std::isfinite(request.minimum_K) ||
       !std::isfinite(request.maximum_K) || request.minimum_K<=0 || request.maximum_K<request.minimum_K)
        throw std::runtime_error("Invalid saturated nozzle P,S request");

    const double low=std::max(curve.floor_K,request.minimum_K);
    const double high=std::min(curve.ceiling_K,request.maximum_K);
    if(low>high)throw InverseRootNotBracketed("Saturated nozzle temperature range is empty");
    // At a shared NASA endpoint the upper fit wins, even if the endpoint
    // is the chamber itself. Never use points on opposite sides to bracket P.
    std::set<double> starts{low};
    for(const auto& name:q.candidates) {
        if(q.budget)q.budget->checkpoint();
        for(const auto& fit:find_species(data,name).intervals)
            if(fit.minimum_K>low && fit.minimum_K<=high)starts.insert(fit.minimum_K);
    }
    PSResult result{};
    std::optional<Point> root, previous_end;
    std::optional<std::pair<Point,Point>> gap;
    bool below=true;
    for(auto it=starts.begin();it!=starts.end();++it) {
        const auto next=std::next(it);
        const double end=next==starts.end() ? high : std::nextafter(*next,*it);
        auto a=curve.probe(*it);
        auto b=end==*it ? a : curve.probe(end);
        if(b.pressure<a.pressure)throw std::runtime_error("Nonmonotonic saturation pressure");
        // Adjacent representable temperatures can straddle a pressure
        // jump. Look for an actual root on every other fit before reporting it.
        if(previous_end && previous_end->pressure<target && target<a.pressure)
            gap=std::make_pair(*previous_end,a);
        previous_end=b;
        if(target<a.pressure)continue;
        below=false;
        if(target>b.pressure)continue;
        unsigned iterations=0;
        while(target!=a.pressure && target!=b.pressure) {
            const double mid=a.temperature+(b.temperature-a.temperature)/2;
            if(mid==a.temperature || mid==b.temperature)break;
            if(++iterations>64)throw std::runtime_error("Saturation pressure bisection did not converge");
            auto probe=curve.probe(mid);
            if(probe.pressure<target)a=probe;
            else b=probe;
            if(std::abs(probe.pressure/target-1)<=2e-14)break;
        }
        const auto& best=std::abs(a.pressure-target)<std::abs(b.pressure-target) ? a : b;
        if(std::abs(best.pressure/target-1)>1e-12)
            throw std::runtime_error("Unresolved saturation pressure inside a NASA interval");
        if(curve.vapor(best))continue;
        if(root)throw NozzleTemperatureAmbiguity(target,root->temperature,best.temperature);
        root=best;
        result.temperature_bracket_K={a.temperature,b.temperature};
        result.iterations=iterations;
    }
    if(curve.vapor_inlet && !root) {
        std::vector<std::string> warnings;
        FrozenSearch gas{warnings};
        gas.mode_label="Сопло";
        gas.narrow_phase_brackets=true;
        auto vapor=request;
        vapor.minimum_K=low;
        vapor.maximum_K=high;
        vapor.candidates=curve.vapor_names();
        result=gas.equilibrium(vapor,data);
        if(!warnings.empty())throw NozzlePhaseLimit(warnings.front());
        result.tp_result=curve.verify_vapor(q,result.tp_result,data);
        result.entropy_residual_J_per_K=result.tp_result.properties.entropy_J_per_K-curve.entropy;
        return result;
    }
    if(!root && gap) {
        const auto& [left,right]=*gap;
        std::ostringstream message;
        message.imbue(std::locale::classic());
        message<<std::setprecision(16)<<"Сопло. На стыке таблиц NASA при "<<right.temperature
               <<" К давление насыщения меняется с "<<left.pressure/1e6<<" до "<<right.pressure/1e6
               <<" МПа. Заданное давление "<<target/1e6<<" МПа попадает в разрыв.";
        throw SaturationPressureGap(target,message.str());
    }
    if(below)throw PSEntropyBelowRange("Сопло. Давление ниже границы участка насыщения.");
    if(!root)throw InverseRootNotBracketed("Сопло. Давление насыщения не найдено на непрерывных участках.");
    result.tp_result=curve.verify(q,*root,data,target);
    result.target_entropy_J_per_K=curve.entropy;
    result.entropy_residual_J_per_K=result.tp_result.properties.entropy_J_per_K-curve.entropy;
    result.entropy_scale_J_per_K=curve.scale;
    return result;
}
}
