#pragma once
#ifndef ETHERMO_DOS_SHOCK_TESTING
#error This header is only available to the DOS test target.
#endif
#include "calculation_budget.hpp"
#include "dos_report.hpp"
#include "shock_segment_search.hpp"
#include <functional>
#include <utility>

namespace ethermo::testing {
SegmentAttempt solve_mx_segments_for_test(const DosJob& job,DosPoint& point,double lo,double hi,
        const std::vector<Species>& data,const CalculationBudget& budget,
        const std::function<SegmentAttempt(double,double,InverseDomain)>& solve_interval);
void set_before_mx_publish(std::function<void(DosPoint&)> callback,CalculationBudget::Now now);
class ScopedBeforeMXPublish {
public:
    ScopedBeforeMXPublish(std::function<void(DosPoint&)> callback,CalculationBudget::Now now) {
        set_before_mx_publish(std::move(callback),std::move(now));
    }
    ~ScopedBeforeMXPublish() { set_before_mx_publish({},{}); }
    ScopedBeforeMXPublish(const ScopedBeforeMXPublish&) = delete;
    ScopedBeforeMXPublish& operator=(const ScopedBeforeMXPublish&) = delete;
};
void set_before_nozzle(std::function<void(const CalculationBudget*)> callback);
#ifdef ETHERMO_DOS_SHOCK_TESTING
void set_shock_segment_override(std::function<ShockSegmentSearch()> callback);
class ScopedShockSegmentOverride {
public:
    explicit ScopedShockSegmentOverride(std::function<ShockSegmentSearch()> callback) { set_shock_segment_override(std::move(callback)); }
    ~ScopedShockSegmentOverride() { set_shock_segment_override({}); }
    ScopedShockSegmentOverride(const ScopedShockSegmentOverride&) = delete;
    ScopedShockSegmentOverride& operator=(const ScopedShockSegmentOverride&) = delete;
};
#endif
void set_after_nozzle_section(std::function<void(std::size_t,const CalculationBudget*)> callback);
class ScopedAfterNozzleSection {
public:
    explicit ScopedAfterNozzleSection(std::function<void(std::size_t,const CalculationBudget*)> callback) { set_after_nozzle_section(std::move(callback)); }
    ~ScopedAfterNozzleSection() { set_after_nozzle_section({}); }
    ScopedAfterNozzleSection(const ScopedAfterNozzleSection&) = delete;
    ScopedAfterNozzleSection& operator=(const ScopedAfterNozzleSection&) = delete;
};
class ScopedBeforeNozzle {
public:
    explicit ScopedBeforeNozzle(std::function<void(const CalculationBudget*)> callback) {
        set_before_nozzle(std::move(callback));
    }
    ~ScopedBeforeNozzle() { set_before_nozzle({}); }
    ScopedBeforeNozzle(const ScopedBeforeNozzle&) = delete;
    ScopedBeforeNozzle& operator=(const ScopedBeforeNozzle&) = delete;
};
}
