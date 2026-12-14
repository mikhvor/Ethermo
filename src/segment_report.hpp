#pragma once
#include "segment_execute.hpp"
#include <cstddef>
#include <string>

namespace ethermo {
// Presentation only: does not authenticate worker output or verify physics.
// Throws on inconsistent state, non-finite numbers, or output exceeding limit;
// never returns a truncated document. UTF-8 input strings are preserved.
std::string segment_report_json(const SegmentExecution&, std::size_t max_bytes = 8*1024*1024);

// Keep only the rendered points between batches. Each append validates a
// complete execution before committing its bytes and counts to the report.
class SegmentReportSeries {
    SegmentExecution totals_;
    std::string points_;
    static constexpr std::size_t limit_=32*1024*1024;
public:
    SegmentReportSeries(double lo,double hi) {totals_.plan.minimum_K=lo;totals_.plan.maximum_K=hi;}
    void append(const SegmentExecution& part);
    std::string finish(const std::string& reason);
    const SegmentExecution& totals() const {return totals_;}
};
}
