#!/usr/bin/env python3
"""Exact rational and finite Taylor checks for the analytic closure."""

from fractions import Fraction as F
from math import factorial

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


N0, H0, a0, D0 = F(1000), F(117), F(499, 500), F(193, 200)
lt("H > 117 from the disk", F(1, 250) * H0**2 + 8 * H0, N0)
gt("D > .965", 1 - 8 / (a0 * H0), D0**2)
lt("D < 1.003", 1 / a0, F(1003, 1000))
DH = D0 * H0
c = F(103, 100)
lt("logarithmic coefficient below 1.03", 1 / (1 - 5 * F(251, 500) / DH), c)
Tc = sum(c**j / factorial(j) for j in range(11))
gt("exp(c) Taylor lower reciprocal", Tc, F(100000, 35701))
gt("exp(c) Taylor lower 2.8", Tc, F(14, 5))
gt("exp(13c) lower", F(14, 5)**13, 600000)
mass_lower = (1 - F(35701, 100000)) / c**2 - F(1, 600000) / c
gt("closed-form first moment", mass_lower, F(303, 500))
gt("individual radial moment", F(59, 100) / F(1003, 1000)**2, F(29, 50))
head = F(1, 8) / (1 - F(251, 1000) / DH) / F(59, 100)
lt("head probability", head, F(213, 1000))
T5 = sum(F(5)**j / factorial(j) for j in range(15))
gt("exp(5) Taylor lower", T5, 148)
tail = (F(43, 3) + F(273, 3) / DH) / 148
lt("tail probability", tail, F(103, 1000))
gt("central radial mass", 1 - F(213, 1000) - F(103, 1000), F(17, 25))

quad_coeff = 1 / (a0**2 * 2 * (1 - F(251, 500) / H0))
lt("log L quadratic coefficient", quad_coeff, F(51, 100))
lt("telescoping coefficient", 6 / D0**2, F(13, 2))
gt("square-root upper", F(501, 5000)**2, F(1, 100) / a0)
telescoping = F(13, 2) * (F(1, 200) + F(501, 5000))
lt("telescoping error", telescoping, F(171, 250))
gt("primitive contradiction after telescoping", F(83, 100) - telescoping, F(1, 1000))

gt("rest squared mass", F(999, 4), F(249, 1000) * 1000)
gt("small-index residual", F(28, 10000) * F(58, 100), F(3, 5000))
gt("large good residual", F(9, 100) * F(249, 1000) * F(58, 100), F(3, 5000))
gt("large eligible residual", F(45, 10000) * F(249, 1000) * F(58, 100), F(3, 5000))
assert F(3, 5000) * F(1, 200) == F(3, 10**6)
assert N0**(-2) == F(1, 10**6)

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons and 2 final identities passed.")
