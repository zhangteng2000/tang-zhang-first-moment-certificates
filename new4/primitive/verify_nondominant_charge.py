#!/usr/bin/env python3
"""Exact constants for the uniform non-dominant angular theorem."""

from fractions import Fraction as F
from math import factorial

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


a0, D0, H0 = F(499, 500), F(193, 200), F(117)
lt("negative z bound", F(251, 500) / (D0 * H0), F(1, 200))
gt("common f prefactor", (1 - 5 / (D0 * a0 * H0)) / F(1003, 1000), F(19, 20))
zlo, zhi = -F(1, 200), F(5, 6)
f1 = lambda z: F(19, 10) / (z + 2)**2
f2 = lambda z: F(19, 4) / (1 + 5 * z)**2
gt("low-z f lower 1", f1(zhi), F(3, 20))
gt("low-z f lower 2", f2(zhi), F(3, 20))
lt("low-z f upper", f1(zlo), F(1, 2))
gt("exp(.6) Taylor lower", sum(F(3, 5)**j / factorial(j) for j in range(4)), F(250, 139))
gt("exp(2) Taylor lower", sum(F(2)**j / factorial(j) for j in range(7)), F(125, 17))
gt("H1 increasing", F(33, 500), F(57, 100) / 27)
gt("H2 decreasing", F(57, 40) * (9 + 5 * zhi) / (1 + 5 * zhi)**3, F(33, 500))
H1 = lambda z: (1 + z) * (F(57, 100) / (z + 2)**2 + F(33, 500))
H2 = lambda z: (1 + z) * (F(57, 40) / (1 + 5 * z)**2 + F(33, 500))
gt("H1 left endpoint", H1(zlo), F(1, 5))
gt("H2 right endpoint", H2(zhi), F(1, 5))
gt("negative-z lower ratio", F(13, 80), F(4, 25))
lt("negative-z upper ratio", F(200, 199), F(101, 100))
gt("positive-z first geometry", 24 - F(55, 2) * zhi, 0)
gt("positive-z second geometry", 9 - 6 * zhi - F(11, 2) * zhi**2, 0)
gt("low-z full coefficient", F(17, 125) * (F(4, 25) - F(101, 100000)), F(27, 1250))

fmin, fmax = F(19, 144), F(9, 50)
lt("high-z f upper", f2(zhi), fmax)
poly = lambda v: v - 2 * v**2 + F(8, 3) * v**3 - F(8, 3) * v**4
line = lambda v: F(11, 20) * v + F(289, 10000)
gt("high-z h line left", poly(fmin), line(fmin))
gt("high-z h line right", poly(fmax), line(fmax))
G = lambda z: F(17, 25) * (10 + 5 * z) / (23 - 12 * z) * line(F(19, 144) + F(95, 432) * (1 - z))
gt("high-z concave quadratic left", G(zhi), F(9, 100))
gt("high-z concave quadratic right", G(F(1)), F(9, 100))
gt("high-z non-dominant coefficient", F(9, 100) * F(141, 625), F(1, 50))
lt("common radial charge", 2 / (a0 * H0), F(43, 2500))
gt("large m implies high z", F(22, 25) - 1 / H0, F(5, 6))

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons passed.")
