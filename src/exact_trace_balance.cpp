#include "exact_trace_balance.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace ethermo::exact_trace_balance {
namespace {
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53,
              "IEEE-754 binary64 required");
struct ExactOverflow final : std::runtime_error {
    using std::runtime_error::runtime_error;
};
// Products use a common unit of 2^-4296. For 128 binary64 gases,
// determinant sums and threshold cross-products occupy fewer than 8644 bits;
// 272 32-bit limbs provide 8704 bits. Every operation still checks overflow.
constexpr size_t LIMBS = 272;
struct UInt {
    std::array<uint32_t, LIMBS> a{};
    bool zero() const {
        for (auto x : a)
            if (x)
                return false;
        return true;
    }
};
int cmp(const UInt& a, const UInt& b) {
    for (size_t i = LIMBS; i-- > 0;)
        if (a.a[i] != b.a[i])
            return a.a[i] > b.a[i] ? 1 : -1;
    return 0;
}
UInt from64(uint64_t v) {
    UInt x;
    x.a[0] = uint32_t(v);
    x.a[1] = uint32_t(v >> 32);
    return x;
}
UInt add(const UInt& a, const UInt& b) {
    UInt r;
    uint64_t c = 0;
    for (size_t i = 0; i < LIMBS; ++i) {
        uint64_t t = uint64_t(a.a[i]) + b.a[i] + c;
        r.a[i] = uint32_t(t);
        c = t >> 32;
    }
    if (c)
        throw ExactOverflow("exact add overflow");
    return r;
}
UInt sub(const UInt& a, const UInt& b) {
    if (cmp(a, b) < 0)
        throw std::logic_error("negative unsigned subtraction");
    UInt r;
    uint64_t borrow = 0;
    for (size_t i = 0; i < LIMBS; ++i) {
        uint64_t x = a.a[i], y = uint64_t(b.a[i]) + borrow;
        r.a[i] = uint32_t(x - y);
        borrow = x < y;
    }
    return r;
}
UInt shift(const UInt& x, unsigned bits) {
    UInt r;
    const size_t words = bits / 32;
    const unsigned rem = bits % 32;
    for (size_t i = 0; i < LIMBS; ++i)
        if (x.a[i]) {
            size_t j = i + words;
            if (j >= LIMBS)
                throw ExactOverflow("exact shift overflow");
            r.a[j] |= x.a[i] << rem;
            if (rem && (x.a[i] >> (32 - rem))) {
                if (j + 1 >= LIMBS)
                    throw ExactOverflow("exact shift overflow");
                r.a[j + 1] |= x.a[i] >> (32 - rem);
            }
        }
    return r;
}
UInt mul(const UInt& a, const UInt& b, const std::function<void()>& ck) {
    UInt r;
    // Multipliers are often only a few words long. Preserve all overflow and
    // carry checks while skipping their trailing zero words.
    size_t b_end = LIMBS;
    while (b_end && !b.a[b_end - 1])
        --b_end;
    for (size_t i = 0; i < LIMBS; ++i)
        if (a.a[i]) {
            ck();
            uint64_t carry = 0;
            size_t j = 0;
            for (; j < b_end; ++j) {
                if (i + j >= LIMBS) {
                    if (b.a[j] || carry)
                        throw ExactOverflow("exact multiplication overflow");
                    continue;
                }
                uint64_t v = uint64_t(a.a[i]) * b.a[j] + r.a[i + j] + carry;
                r.a[i + j] = uint32_t(v);
                carry = v >> 32;
            }
            while (carry) {
                if (i + j >= LIMBS)
                    throw ExactOverflow("exact multiplication overflow");
                uint64_t v = uint64_t(r.a[i + j]) + carry;
                r.a[i + j] = uint32_t(v);
                carry = v >> 32;
                ++j;
            }
        }
    return r;
}
struct Signed {
    int sign{};
    UInt magnitude;
};
Signed combine(const Signed& a, const Signed& b) {
    if (!a.sign)
        return b;
    if (!b.sign)
        return a;
    if (a.sign == b.sign)
        return {a.sign, add(a.magnitude, b.magnitude)};
    const int c = cmp(a.magnitude, b.magnitude);
    if (!c)
        return {};
    return c > 0 ? Signed{a.sign, sub(a.magnitude, b.magnitude)}
                 : Signed{b.sign, sub(b.magnitude, a.magnitude)};
}
struct Decoded {
    uint64_t mantissa;
    int exponent;
};
Decoded decode(double v) {
    uint64_t bits = 0;
    std::memcpy(&bits, &v, 8);
    const uint64_t f = bits & ((uint64_t(1) << 52) - 1), e = (bits >> 52) & 2047;
    return e ? Decoded{f | (uint64_t(1) << 52), int(e) - 1023 - 52} : Decoded{f, -1074};
}
// All triple products share 2^-3222. All fourth products share 2^-4296.
Signed triple(const Decoded& a, const Decoded& b, const Decoded& c, int sign,
              const std::function<void()>& ck) {
    if (!a.mantissa || !b.mantissa || !c.mantissa)
        return {};
    UInt q = mul(mul(from64(a.mantissa), from64(b.mantissa), ck), from64(c.mantissa), ck);
    return {sign, shift(q, unsigned(a.exponent + b.exponent + c.exponent + 3222))};
}
Signed determinant(const std::array<Decoded, 3>& b, const std::array<Decoded, 3>& a,
                   const std::array<Decoded, 3>& v, const std::function<void()>& ck) {
    Signed r;
    for (size_t i = 0; i < 3; ++i) {
        ck();
        const size_t j = (i + 1) % 3, k = (i + 2) % 3;
        r = combine(r, triple(b[i], a[j], v[k], 1, ck));
        r = combine(r, triple(b[i], a[k], v[j], -1, ck));
    }
    return r;
}
// For x = 1e-8/2, x - x^3/3 < tanh(x) < x. Integer comparisons
// against these strict bounds certify pass or fail without rounding a ratio;
// the narrow interval between the bounds remains indeterminate.
Status classify_sum_difference(const UInt& S, const UInt& D, const std::function<void()>& ck) {
    const auto x = decode(1e-8 / 2);
    if (x.exponent >= 0)
        return Status::indeterminate;
    const UInt M = from64(x.mantissa), three = from64(3), m3 = mul(mul(M, M, ck), M, ck);
    const unsigned E = unsigned(-x.exponent);
    const UInt factor = sub(shift(mul(three, M, ck), 2 * E), m3);
    if (cmp(shift(D, E), mul(S, M, ck)) >= 0)
        return Status::fail;
    return cmp(shift(mul(three, D, ck), 3 * E), mul(S, factor, ck)) <= 0 ? Status::pass
                                                                         : Status::indeterminate;
}
} // namespace

Result verify(const std::array<double, 3>& inventory, const std::vector<Gas>& gases,
              const std::function<void()>& checkpoint) {
    const auto ck = [&]() {
        if (checkpoint)
            checkpoint();
    };
    try {
        ck();
        if (gases.empty() || gases.size() > 128)
            return {Status::indeterminate, 0};
        std::array<Decoded, 3> b;
        for (size_t j = 0; j < 3; ++j) {
            if (!std::isfinite(inventory[j]) || inventory[j] < 0)
                return {Status::indeterminate, 0};
            b[j] = decode(inventory[j]);
        }
        std::vector<std::array<Decoded, 3>> a(gases.size());
        std::vector<Decoded> n(gases.size());
        for (size_t i = 0; i < gases.size(); ++i) {
            ck();
            if (!std::isfinite(gases[i].amount) || gases[i].amount < std::numeric_limits<double>::min())
                return {Status::indeterminate, 0};
            n[i] = decode(gases[i].amount);
            for (size_t j = 0; j < 3; ++j) {
                if (!std::isfinite(gases[i].atoms[j]) || gases[i].atoms[j] < 0)
                    return {Status::indeterminate, 0};
                a[i][j] = decode(gases[i].atoms[j]);
            }
        }
        unsigned checked = 0;
        bool pending_indeterminate = false;
        // Each nonzero cross product of inventory and an atom vector defines
        // a direction in the balance plane. Accumulate signs only after the
        // determinant has been evaluated exactly.
        for (size_t anchor = 0; anchor < gases.size(); ++anchor) {
            ck();
            UInt P, N;
            bool direction = false;
            for (size_t i = 0; i < gases.size(); ++i) {
                ck();
                const Signed d = determinant(b, a[anchor], a[i], ck);
                if (!d.sign)
                    continue;
                direction = true;
                UInt term =
                    shift(mul(d.magnitude, from64(n[i].mantissa), ck), unsigned(n[i].exponent + 1074));
                if (d.sign > 0)
                    P = add(P, term);
                else
                    N = add(N, term);
            }
            if (!direction)
                continue;
            ++checked;
            if (P.zero() || N.zero())
                return {Status::fail, checked};
            UInt S = add(P, N);
            const int c = cmp(P, N);
            UInt D = c >= 0 ? sub(P, N) : sub(N, P);
            const Status status = classify_sum_difference(S, D, ck);
            if (status == Status::fail)
                return {Status::fail, checked};
            if (status == Status::indeterminate)
                pending_indeterminate = true;
        }
        return {checked && !pending_indeterminate ? Status::pass : Status::indeterminate, checked};
    } catch (const ExactOverflow&) {
        return {Status::indeterminate, 0};
    }
}
}
