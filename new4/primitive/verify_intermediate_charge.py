#!/usr/bin/env python3
"""Exact constants for the full .07 <= W <= .2256 angular comparison."""

from fractions import Fraction as F

checks = []


def lt(name, left, right):
    assert left < right, f"{name}: {left} >= {right}"
    checks.append((name, left, right))


def gt(name, left, right):
    lt(name, right, left)


eps = F(1, 10**8)
a0 = F(499, 500)
D0 = F(193, 200)
H0 = F(117)
p0 = F(22, 25)
z0 = F(87, 100)
gt("z lower", p0 - 1 / H0, z0)
lt("D upper", 1 / a0, F(1003, 1000))
gt("u endpoint comparison", (1 + 5 * z0)**2, 10 * (1 + z0 / 2)**2)
gt("f numerator", 5 * (1 - 5 / (D0 * a0 * H0)) / F(1003, 1000), F(19, 4))
lt("f star upper", F(19, 4) / (1 + 5 * z0)**2, F(1, 6))

line = lambda v: F(11, 20) * v + F(297, 10000)
taylor = lambda v: v - 2 * v**2 + F(8, 3) * v**3 - F(8, 3) * v**4
gt("h lower-line at left endpoint", taylor(F(19, 144)), line(F(19, 144)))
gt("h lower-line at right endpoint", taylor(F(1, 6)), line(F(1, 6)))
G = lambda z: F(17, 25) * (10 + 5 * z) / (23 - 12 * z) * line(F(19, 144) + F(95, 432) * (1 - z))
gt("concave quadratic at z=.87", G(z0), F(183, 2000))
gt("concave quadratic at z=1", G(F(1)), F(183, 2000))

gt("centered endpoint exponent", p0 * H0 - 1, 101)
lt("uniform centered endpoint", 3 * H0**3 * F(10, 27)**101, eps)
gt("k lower as .98p", p0 / 50, (1 + 2 * F(501, 1000)) / H0)
wlo = F(7, 100)
wswitch = F(1, 5)
c, r = F(49, 50), F(1000, 999)
den = 1 - wswitch / (c**2 * (1 - wswitch))
gt("variance denominator", den, 0)
e0 = eps / (H0 * den)
affine = lambda w: c**3 - (c * (1 + c**2) + 2 * r) * w
gt("mean denominator at right endpoint", affine(wswitch), 0)
g = lambda w: 1 / w + 2 * r / affine(w)
lt("convex g at left endpoint", g(wlo), F(179, 10))
lt("convex g at right endpoint", g(wswitch), F(179, 10))
lt("U/W bound", (1 + e0) * F(179, 10), 18)
lt("charge divided W below .2", 4 * (18 + F(25, 22)) / (a0 * 999), F(77, 1000))
lt("charge divided W above .2", 10 / (a0 * H0), F(43, 500))
assert F(183, 2000) - F(43, 500) == F(11, 2000)
assert F(11, 2000) * wlo == F(77, 200000)
gt("uniform residual", F(77, 200000), F(3, 10000))

for name, left, right in checks:
    print(f"PASS {name}: {float(left):.12g} < {float(right):.12g}")
print(f"\nAll {len(checks)} exact rational comparisons and 2 final identities passed.")
