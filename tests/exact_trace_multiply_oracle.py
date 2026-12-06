"""Compare the test-only fixed-width multiplier with Python arbitrary integers.

Usage: python exact_trace_multiply_oracle.py <path-to-diagnostic-executable>
The diagnostic reads two numbers as 272 little-endian 32-bit hexadecimal limbs.
Only the Python standard library is needed; no generated build files are read.
"""

import random
import subprocess
import sys

LIMBS = 272
BITS = 32 * LIMBS
MAX = (1 << BITS) - 1
if len(sys.argv) != 2:
    raise SystemExit("expected diagnostic executable path")
executable = sys.argv[1]


def limbs(value):
    return " ".join(format((value >> (32 * i)) & 0xFFFFFFFF, "x") for i in range(LIMBS))


def check(a, b, label):
    proc = subprocess.run(
        [executable], input=limbs(a) + "\n" + limbs(b) + "\n",
        text=True, capture_output=True, check=True,
    )
    words = proc.stdout.split()
    product = a * b
    if product > MAX:
        if words != ["OVERFLOW"]:
            raise AssertionError((label, "expected overflow", words[:2]))
    elif len(words) != 2 or words[0] != "OK" or int(words[1], 16) != product:
        raise AssertionError((label, "incorrect exact product", words[:1]))


# Include zero, both input orders, the last representable limb, carries spanning
# hundreds of limbs, and overflow both at and beyond the 8704-bit boundary.
directed = [
    (0, 0), (0, MAX), (MAX, 0), (MAX, 1), (1, MAX), (MAX, 2),
    (1 << (BITS - 1), 1), (1 << (BITS - 1), 2),
    (1 << (BITS - 32), (1 << 32) - 1), (1 << (BITS - 32), 1 << 32),
    ((1 << (BITS - 32)) - 1, 2), ((1 << (BITS - 33)) - 1, 3),
    ((1 << (BITS // 2)) - 1, (1 << (BITS // 2)) - 1),
    ((1 << 4097) + 1, (1 << 4607) + 1),
    ((1 << 8000) + (1 << 4000) + 1, (1 << 64) + 1),
]
for index, (a, b) in enumerate(directed):
    check(a, b, f"directed-{index}")
    check(b, a, f"directed-reversed-{index}")

rng = random.Random(2741)
widths = (0, 1, 31, 32, 33, 64, 512, 4000, 8000, BITS - 1, BITS)
for index in range(256):
    check(rng.getrandbits(rng.choice(widths)), rng.getrandbits(rng.choice(widths)),
          f"random-{index}")

print(f"PASS: {2 * len(directed) + 256} exact multiplications and overflow checks")
