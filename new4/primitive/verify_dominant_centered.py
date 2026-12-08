#!/usr/bin/env python3
"""Exact constants for the two-use centered primitive exclusion."""

from fractions import Fraction as F
from math import factorial

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


w = F(1, 25)
p0, H0 = F(979, 1000), F(33)
a0, ell0, k0 = F(969, 1000), F(127, 250), F(917, 1000)
eps = F(1, 10**8)
gt("initial H from Cauchy", (F(100, 33) - 1)**2, F(99, 25))
lt("initial p squared", p0**2, 1 - w)
gt("initial a", 1 - 1 / (p0 * H0), a0)
lt("initial ell", 1 / (1 + a0), ell0)
gt("initial deletion rate", p0 - (1 + 2 * ell0) / H0, k0)
gt("e > 2.7", sum(F(1, factorial(j)) for j in range(5)), F(27, 10))
gt("endpoint exponent", p0 * H0 - 1, 31)
lt("centered endpoint", 3 * H0**3 * F(10, 27)**31, eps)
den = 1 - w / k0**2
gt("first centered denominator", den, 0)
d0 = 2 * F(100, 99) * w / (k0**3 * den)
gt("mean denominator", 1 - d0, 0)
umean = (1 + eps / (H0 * den)) / (1 - d0)
lt("mean bound", umean, F(9, 8))
gt("improved H ratio", 1 / (2 * (F(9, 8) + w / p0)), F(17, 40))
H1 = F(17, 40) * 99
a1, p1, k1, t1 = F(97, 100), F(97, 100), F(23, 25), F(11, 50)
gt("improved a", 1 - 1 / (p0 * H1), a1)
gt("improved p", p0, p1)
ell1 = 1 / (1 + a1)
gt("improved deletion rate", p0 - (1 + 2 * ell1) / H1, k1)
lt("relative radial excess", F(1, 5) + ell1 / H1, t1)
lam = 1 - F(101, 99) * (1 + a1) * t1 / (2 * a1 * p1)
gt("signed Delta coefficient", lam, F(3, 4))
lt("variance denominator loss", w / k1**2, F(1, 20))
main = 2 * F(100, 99) * F(9, 8) * t1 / (a1 * k1**3)
lt("centered principal error", main, F(2, 3))
assert F(3, 4) * F(19, 20) - F(2, 3) == F(11, 240)
lt("absolute endpoint versus final gap", eps, F(11, 480))

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons and 1 final identity passed.")
