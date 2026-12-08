#!/usr/bin/env python3
"""Exact constants for the full N >= 1000, W <= .07 centered theorem."""

from fractions import Fraction as F
from math import factorial

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


w = F(7, 100)
p0, H0, a0 = F(241, 250), F(100), F(989, 1000)
ell0, k0 = F(503, 1000), F(943, 1000)
eps = F(1, 10**8)
gt("initial H from Cauchy", (F(1000, 100) - 1)**2, w * 999)
lt("initial p squared", p0**2, 1 - w)
gt("initial a", 1 - 1 / (p0 * H0), a0)
lt("initial ell", 1 / (1 + a0), ell0)
gt("initial deletion rate", p0 - (1 + 2 * ell0) / H0, k0)
gt("e > 2.7", sum(F(1, factorial(j)) for j in range(5)), F(27, 10))
gt("endpoint exponent", p0 * H0 - 1, 95)
gt("endpoint monotonicity", p0 * H0, 3)
lt("centered endpoint", 3 * H0**3 * F(10, 27)**95, eps)
den0 = 1 - w / k0**2
gt("first centered denominator", den0, 0)
d0 = 2 * F(1000, 999) * w / (k0**3 * den0)
gt("mean denominator", 1 - d0, 0)
U0 = (1 + eps / (H0 * den0)) / (1 - d0)
lt("first mean bound", U0, F(49, 40))
gt("improved H ratio", 1 / (2 * (F(49, 40) + w / p0)), F(5, 13))
gt("m/(2N) > 1/3", F(999, 2000), F(1, 3))
lt("sqrt(W/(1-W)) < 1/3", w / (1 - w), F(1, 9))

x = F(1, 999)
A = F(13, 5) / p0
a = 1 - A * x
c = 1 - 2 * A * x
gt("a_x positive at final endpoint", a, 0)
gt("c_x positive at final endpoint", c, 0)
gt("inner d denominator", c**2 * (1 - w) - w, 0)
d = 2 * (1 + x) * w / (c * (c**2 * (1 - w) - w))
dprime = 2 * w / (1 - 2 * w) * (F(999, 1000) + 2 * A + 4 * A * (1 - w) / (1 - 2 * w))
gt("uniform d derivative", dprime, 2)
gt("L denominator at final endpoint", 1 + 2 * x - d, 0)
L = 1 / (1 + 2 * x - d)
D = 1 - w / (c**2 * (1 - w))
gt("D positive at final endpoint", D, 0)
lt("refined mean endpoint error coefficient", L / (p0 * F(5 * 999, 13) * D), 1)
tau_upper = F(34294, 125000)
gt("rational upper bound for sqrt(7/93)", tau_upper**2, F(7, 93))
lam = 1 - (1 + 2 * x) * (1 + a) * tau_upper / (2 * a)
gt("lambda positive at final endpoint", lam, 0)
gap = D * lam - 2 * (1 + x) * (L + eps) * tau_upper / (a * c**3)
gt("uniform relative contradiction", gap, F(1, 5000))
lt("endpoint versus absolute gap", eps, F(1, 10000))

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons passed.")
