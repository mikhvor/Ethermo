// Test-only executable.  Includes the implementation to exercise the internal
// fixed-width multiplier directly; do not link it against ethermo_core.
#include "../src/exact_trace_balance.cpp"

#include <iomanip>
#include <iostream>

using namespace ethermo::exact_trace_balance;

int main() {
    UInt a, b;
    for (auto& limb : a.a)
        if (!(std::cin >> std::hex >> limb)) return 2;
    for (auto& limb : b.a)
        if (!(std::cin >> std::hex >> limb)) return 2;

    try {
        const auto product = mul(a, b, [] {});
        std::cout << "OK ";
        for (size_t i = LIMBS; i-- > 0;)
            std::cout << std::hex << std::setfill('0') << std::setw(8) << product.a[i];
        std::cout << '\n';
    } catch (const ExactOverflow&) {
        std::cout << "OVERFLOW\n";
    }
}
