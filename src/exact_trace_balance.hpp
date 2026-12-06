#pragma once
#include <array>
#include <functional>
#include <vector>
namespace ethermo::exact_trace_balance {
enum class Status { pass, fail, indeterminate };
struct Gas {
    std::array<double, 3> atoms;
    double amount;
};
struct Result {
    Status status;
    unsigned anchors_checked;
};
// Exact binary64 arithmetic for neutral gas compositions with three elements.
// Input amounts must be positive finite normal values; inventories and atom counts
// must be finite and nonnegative. Invalid input, overflow, rank deficiency, and
// inconclusive comparisons return indeterminate. Checkpoint exceptions propagate.
// PASS certifies only the strict algebraic balance criterion, not physical accuracy.
// At most 128 gases are accepted. Supply a budget/cancellation checkpoint.
Result verify(const std::array<double, 3>& inventory, const std::vector<Gas>& gases,
              const std::function<void()>& checkpoint);
}