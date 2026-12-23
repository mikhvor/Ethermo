#include "shock_segment_search.hpp"
#include "dos_parser.hpp"
#include <cmath>
#include <stdexcept>

namespace ethermo {
ShockSegmentSearch search_shock_segments(const ShockRequest& input, double jump,
    const std::vector<std::string>& exclusions, const std::vector<Species>& catalog,
    const CalculationBudget& budget) {
    if (!std::isfinite(jump) || jump <= 0)
        throw std::runtime_error("Invalid shock velocity jump");
    if (!input.candidates.empty())
        throw std::runtime_error("Shock segment search requires automatic candidate selection");
    if (input.budget && input.budget != &budget)
        throw std::runtime_error("Conflicting shock segment calculation budgets");
    ShockSegmentSearch out;
    try {
        out.plan = plan_shock_temperature_segments(input.element_moles, input.ionized,
            exclusions, input.minimum_K, input.maximum_K, catalog, {}, &budget);
    } catch (const CalculationCancelled& e) {
        out.interrupted = true; out.stop_reason = e.what(); return out;
    }
    const auto& plan = *out.plan;
    out.attempts.resize(plan.segments.size());
    // Populate all metadata before numerical work so unsearched segments retain
    // their coverage even if the shared budget is exhausted later.
    for (std::size_t i = 0; i < plan.segments.size(); ++i) {
        const auto& s = plan.segments[i]; auto& a = out.attempts[i];
        for (auto k : s.coverage.available) {
            const auto& v = plan.species.at(k);
            (v.condensed && !input.allow_condensed ? a.omitted_condensed : a.candidates).push_back(v.name);
        }
        for (auto k : s.coverage.unavailable) {
            const auto& v = plan.species.at(k);
            a.unavailable.push_back(v.name);
            if (v.condensed) a.omitted_condensed.push_back(v.name);
        }
    }
    std::size_t retained_traces=0;
    auto scratch=std::make_unique<ShockPressureTrace>();
    for (std::size_t i = plan.segments.size(); i-- > 0;) {
        auto& attempt = out.attempts[i]; const auto& segment = plan.segments[i];
        ShockPressureTrace* trace=nullptr;
        const auto record_scan = [&](ShockSegmentStatus status, const std::exception& e) {
            try { budget.checkpoint(); }
            catch (const CalculationCancelled& stopped) {
                out.interrupted = true;
                out.stop_reason = stopped.what();
                return false;
            }
            if(trace)attempt.expansion_edges=trace->expansion_edges;
            attempt.status = status;
            attempt.error = e.what();
            return true;
        };
        try {
            budget.checkpoint();
            out.attempted_order.push_back(i);
            if (!segment.has_search_interval) throw std::runtime_error("No searchable interior interval");
            if (attempt.candidates.empty()) throw std::runtime_error("No available gas candidates");
            if (input.ionized) {
                validate_ion_candidates(input.element_moles,segment.first_interior_K,attempt.candidates,catalog,true,exclusions,&budget);
                validate_ion_candidates(input.element_moles,segment.last_interior_K,attempt.candidates,catalog,true,exclusions,&budget);
                validate_automatic_neutral_coverage(input.element_moles,attempt.candidates,catalog,exclusions,{},&budget,!input.allow_condensed);
            }
            auto q = input;
            q.minimum_K = segment.first_interior_K;
            q.maximum_K = segment.last_interior_K;
            q.candidates = attempt.candidates;
            q.budget = &budget;
            trace=scratch.get();
            if(retained_traces<8) {attempt.pressure_trace=std::make_shared<ShockPressureTrace>();trace=attempt.pressure_trace.get();++retained_traces;}
            else attempt.pressure_trace_omitted=true;
            auto result = solve_shock_velocity_auto_strict(q, jump, catalog,*trace);
            budget.checkpoint();
            attempt.expansion_edges=trace->expansion_edges;
            attempt.result = std::move(result);
            attempt.status = ShockSegmentStatus::found;
        } catch (const CalculationCancelled& e) {
            out.interrupted = true; out.stop_reason = e.what(); break;
        } catch (const ShockAllSampledEnergyUnbracketed& e) {
            if (!record_scan(ShockSegmentStatus::sampled_unbracketed, e)) break;
        } catch (const ShockSampledVelocityUnbracketed& e) {
            if (!record_scan(ShockSegmentStatus::velocity_unbracketed, e)) break;
        } catch (const std::runtime_error& e) {
            attempt.status = ShockSegmentStatus::failed; attempt.error = e.what();
            out.interrupted=true;out.stop_reason=e.what();break;
        } catch (const std::exception& e) {
            attempt.status=ShockSegmentStatus::failed;attempt.error=e.what();out.interrupted=true;out.stop_reason=e.what();break;
        } catch (...) {
            attempt.status=ShockSegmentStatus::failed;attempt.error="Unknown shock search failure";out.interrupted=true;out.stop_reason=attempt.error;break;
        }
    }
    return out;
}
}
