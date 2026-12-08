#!/usr/bin/env python3
"""Exact constants for the full-degree W <= 1/30 centered exclusion."""

from fractions import Fraction as F
from math import factorial

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


w = F(1, 30)
H = F(31, 2)
p = F(983, 1000)
a = F(467, 500)
k = F(853, 1000)
s = F(183, 1000)
eps = F(1, 125)
assert H * 2 == 31
lt("p lower bound squared", p**2, 1 - w)
gt("a from eligibility", 1 - 1 / (p * H), a)
gt("R exceeds 3/2", p * H, F(3, 2))
gt("K/H lower bound", p - 2 / H, k)
gt("endpoint monotonicity", p * H, 3)
gt("e > 19/7 from positive Taylor sum", sum(F(1, factorial(j)) for j in range(6)), F(19, 7))
gt("endpoint exponent", p * H - 1, 14 + F(23, 100))
endpoint = 3 * H**3 * F(7, 19)**14 * F(100, 123)
lt("uniform primitive endpoint", endpoint, eps)
D = 1 - w / k**2
gt("first centered variance denominator", D, 0)
d = 2 * F(31, 30) * w / (k**3 * D)
gt("mean denominator", 1 - d, 0)
U = (1 + eps / (H * D)) / (1 - d)
lt("mean bound", U, F(17, 15))
gt("m/(2N) exceeds 1/3", F(30, 62), F(1, 3))
lt("sqrt(W/(1-W)) below 1/3", w / (1 - w), F(1, 9))
gt("sqrt W upper bound squared", s**2, w)
lam = 1 - F(16, 15) * (1 + a) * s / (2 * a * p)
gt("signed Delta coefficient", lam, F(397, 500))
lt("variance loss", w / k**2, F(23, 500))
main = 2 * F(31, 30) * F(17, 15) * s / (a * k**3)
lt("centered principal term", main, F(37, 50))
assert F(397, 500) * F(477, 500) - F(37, 50) == F(4369, 250000)
gt("absolute gap exceeds endpoint", F(4369, 500000), eps)

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons and 2 identities passed.")
