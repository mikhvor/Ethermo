#pragma once
#include "segment_execute.hpp"
#include <cstddef>
#include <string>

namespace ethermo {
// Presentation only: does not authenticate worker output or verify physics.
// Throws on inconsistent state, non-finite numbers, or output exceeding limit;
// never returns a truncated document. UTF-8 input strings are preserved.
std::string segment_report_json(const SegmentExecution&, std::size_t max_bytes = 8*1024*1024);
}
