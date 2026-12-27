#include "nozzle_condensed_throat.hpp"
#include "nozzle_condensed.hpp"
#include "mx_ps.hpp"
#include "nozzle_temperature.hpp"
#include <chrono>
#include <cmath>
#include <exception>
#include <set>
#include <stdexcept>

namespace ethermo {
namespace {
std::set<std::string> phases(const Result& state) {
    std::set<std::string> solids;
    double gas=0;
    for (const auto& amount:state.amounts) {
        if (!std::isfinite(amount.moles) || amount.moles<0)
            throw std::runtime_error("Invalid amount in condensed throat");
        if (amount.moles>0) {
            if (amount.condensed) solids.insert(amount.name);
            else gas+=amount.moles;
        }
    }
    if (!std::isfinite(gas) || gas<=0) throw std::runtime_error("Condensed throat requires a positive gas phase");
    return solids;
}
void phase_warnings(FrozenSearch& search,const NozzleThroatResult& result) {
    if(result.sound_limits) {
        const std::string mode=search.mode_label;
        search.warn(mode+". Максимум расхода совпадает с началом конденсации в пределах точности поиска. "+
                    (search.narrow_phase_brackets ? "Показано состояние со стороны газа. " :
                                                    "Для замораживания взят проверенный состав со стороны газа. ")+
                    "Показаны две односторонние оценки скорости звука.");
    }
    for(const auto& message:result.warnings)search.warn(std::string(search.mode_label)+". "+message);
}
}
NozzleThroatResult solve_nozzle_condensed_throat(const NozzleRequest& original,
                                                  const std::vector<Species>& data,FrozenSearch* segments) {
    CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
    if (original.budget && original.chamber.budget && original.budget!=original.chamber.budget)
        throw std::runtime_error("Conflicting condensed throat budgets");
    auto request=original;
    request.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);
    request.chamber.budget=request.budget;
    request.budget->checkpoint();
    const auto chamber=segments ? segments->inlet_state(request.chamber,data) : solve(request.chamber,data);
    const auto active=phases(chamber);
    const bool phase_change=segments && segments->allow_condensation && active.empty();
    if (active.empty() && !phase_change) throw std::runtime_error("Condensed throat requires an active condensed phase");
    auto result=solve_nozzle_throat_with_evaluator(request,[&](double pressure) {
        request.budget->checkpoint();
        auto probe=request; probe.exit_pressure_Pa=pressure;
        auto state=solve_nozzle_pure_condensed(probe,data,segments);
        const auto downstream=phases(state.exit.tp_result);
        if (phases(state.chamber)!=active || (!phase_change && downstream!=active))
            throw std::runtime_error("Condensed throat active phases changed");
        request.budget->checkpoint();
        return state;
    },phase_change);
    // The generic search is also used for gas-only flow; avoid presenting its
    // gas-specific label for this homogeneous two-phase approximation.
    if(!phase_change)result.warnings.clear();
    else phase_warnings(*segments,result);
    result.warnings.push_back("Observed local homogeneous two-phase flow maximum only. Condensed volume and phase slip are neglected. The phases share one velocity. Acoustic estimates use equilibrium volume derivatives and are not validated for real two-phase flow. Mass flux, specific area and vacuum impulse are model approximations. Scan covers 0.01–0.98 of chamber pressure. Failed probes are not physical boundaries. Stability, existence and uniqueness between probes and outside the local bracket are not established.");
    return result;
}
NozzleThroatResult solve_nozzle_condensed_throat_strict(const NozzleRequest& original,
                                                  const std::vector<Species>& data,ThroatTrace& trace,FrozenSearch* segments) {
    trace.reset();
    try {
    CalculationBudget local(CalculationBudget::Clock::now()+std::chrono::seconds(5));
    if(original.budget && original.chamber.budget && original.budget!=original.chamber.budget)
        throw std::runtime_error("Conflicting condensed throat budgets");
    auto request=original;
    request.budget=original.budget?original.budget:(original.chamber.budget?original.chamber.budget:&local);
    request.chamber.budget=request.budget;
    request.budget->checkpoint();
    const auto chamber=segments ? segments->inlet_state(request.chamber,data) : solve(request.chamber,data);
    const auto active=phases(chamber);
    const bool phase_change=segments && segments->allow_condensation && active.empty();
    if(active.empty() && !phase_change)throw std::runtime_error("Condensed throat requires an active condensed phase");
    auto result=solve_nozzle_throat_strict(request,[&](double pressure) {
        request.budget->checkpoint();
        auto probe=request;probe.exit_pressure_Pa=pressure;probe.allow_local_ps_fallback=true;
        probe.local_ps_trace=trace.count && !trace.dropped?&trace.local_ps[trace.count-1]:nullptr;
        try {
            auto state=solve_nozzle_pure_condensed(probe,data,segments);
            if(phases(state.chamber)!=active || (!phase_change && phases(state.exit.tp_result)!=active))
                throw std::runtime_error("Condensed throat active phases changed");
            request.budget->checkpoint();return state;
        } catch(const PSEntropyBelowRange&) {
            // Only a verified cold edge of the segmented search may be
            // skipped. The strict scan still rejects any interior gap.
            if(!segments)throw;
            std::throw_with_nested(ThroatRecoverableError("Target entropy below the verified temperature range"));
        } catch(const PSPhaseMismatch& e) {
            std::throw_with_nested(ThroatRecoverableError(e.what()));
        } catch(const ThroatRecoverableError& e) {
            std::throw_with_nested(std::runtime_error(e.what()));
        }
    },trace,phase_change);
    if(phase_change)phase_warnings(*segments,result);
    else result.warnings.clear();
    result.warnings.push_back("Observed local homogeneous two-phase flow maximum only. Condensed volume and phase slip are neglected; phases share one velocity. Sound speed is the effective equilibrium derivative in this model, not validated real two-phase acoustics. Scan covers 0.01–0.98 of chamber pressure; rejected edge probes are unchecked regions, not physical boundaries. Stability, existence and uniqueness between probes and outside the local bracket are not established.");
    return result;
    } catch(const CalculationCancelled& e) {trace.interrupted=true;trace.interruption_reason=e.reason();throw;}
}
}
