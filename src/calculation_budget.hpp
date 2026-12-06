#pragma once

#include <atomic>
#include <chrono>
#include <exception>
#include <functional>
#include <memory>
#include <utility>

namespace ethermo {

// A stop request is not a failed numerical iterate and must never be treated
// as one by an enclosing search, fallback, or line search.
class CalculationCancelled final : public std::exception {
public:
    enum class Reason { cancelled, deadline };
    explicit CalculationCancelled(Reason reason) noexcept : reason_(reason) {}
    Reason reason() const noexcept { return reason_; }
    const char* what() const noexcept override {
        return reason_ == Reason::cancelled ? "Calculation cancelled" : "Calculation deadline exceeded";
    }
private:
    Reason reason_;
};

class CancellationState final {
public:
    void cancel() noexcept { cancelled_.store(true, std::memory_order_relaxed); }
    bool cancelled() const noexcept { return cancelled_.load(std::memory_order_relaxed); }
private:
    std::atomic<bool> cancelled_{false};
};

// Cooperative only: arbitrary callbacks and blocking system calls cannot be
// interrupted. Keep this object alive until all requests using it have ended.
class CalculationBudget final {
public:
    using Clock = std::chrono::steady_clock;
    using TimePoint = Clock::time_point;
    using Now = std::function<TimePoint()>;
    explicit CalculationBudget(TimePoint deadline = (TimePoint::max)(), Now now = {},
                               std::shared_ptr<CancellationState> token = {})
        : deadline_(deadline), now_(std::move(now)), token_(std::move(token)) {}
    void cancel() noexcept { cancelled_.store(true, std::memory_order_relaxed); }
    void checkpoint() const {
        if ((cancelled_.load(std::memory_order_relaxed) || (token_ && token_->cancelled())))
            throw CalculationCancelled(CalculationCancelled::Reason::cancelled);
        if (deadline_ != (TimePoint::max)() && (now_ ? now_() : Clock::now()) >= deadline_)
            throw CalculationCancelled(CalculationCancelled::Reason::deadline);
        if ((cancelled_.load(std::memory_order_relaxed) || (token_ && token_->cancelled())))
            throw CalculationCancelled(CalculationCancelled::Reason::cancelled);
    }
private:
    const TimePoint deadline_;
    const Now now_;
    const std::shared_ptr<CancellationState> token_;
    std::atomic<bool> cancelled_{false};
};
} // namespace ethermo
