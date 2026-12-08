"""Exact algebra and rational checks for translated_canonical_barrier.tex.

These checks do not replace the analytic proof of the inequalities.
No numerical grid or floating-point tolerance is used.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import sympy as s

N, e, t = s.symbols("N e t", positive=True)
k = 2 / (1 + e)
delta = 2 * e / (1 + e)
d = 2 * (t + e) / ((1 + e) * (1 + t))
beta = 2 * (t - e) / (1 + e) ** 2
Delta = 2 * (t + e) / (1 + e) ** 2
U = N * (1 - e) / 2
Z = (1 - beta * U) * (1 + Delta * U) - 1
K = N * delta * d / (1 + Delta * U)
kappa = k * (1 + Z) * K / ((beta + Delta) * Z * (1 + K))
K0 = 2 * (1 + e) ** 2 * (N + 1 + e) / (
    (1 - e) * (N * (1 + 4 * e - e**2) + 2 * (1 + e) ** 2)
)
eta = 1 + 2 * N * e * (1 - e) / ((1 + e) * (1 + (N + 1) * e))
relation = (N + 1 + e) * t**2 - e * (1 + (N + 1) * e)


def remainder(expr):
    numerator = s.together(expr).as_numer_denom()[0]
    return s.factor(s.rem(numerator, relation, t))


assert remainder(kappa - K0 * (1 - eta * t) / (1 - t)) == 0
Z_closed = N * e * (1 - e) * (
    N * (1 + 4 * e - e**2) + 2 * (1 + e) ** 2
) / ((1 + e) ** 3 * (N + 1 + e))
assert remainder(Z - Z_closed) == 0
assert s.expand((1 + e) ** 2 - (1 - e) ** 2 * (1 + 4 * e - e**2)) == s.expand(
    e**2 * (3 - e) ** 2
)

rows = []
for minimum_N, maximum_e, t_denominator, target in [
    (200, F(1, 99), 80, F(19, 10)),
    (100, F(3, 197), 50, F(37, 20)),
    (50, F(1, 44), 32, F(7, 4)),
]:
    t_square_margin = (
        F(1, t_denominator**2) - maximum_e**2 - maximum_e / (minimum_N + 1)
    )
    lower_bound = (
        F(2 * (minimum_N + 1), minimum_N + 2)
        * (1 - maximum_e)
        * F(t_denominator - 3, t_denominator - 1)
    )
    margin = lower_bound - target
    assert t_square_margin > 0 and margin > 0
    rows.append(
        {
            "minimum_N": minimum_N,
            "maximum_e": str(maximum_e),
            "strict_t_upper_bound": str(F(1, t_denominator)),
            "t_square_margin": str(t_square_margin),
            "kappa_lower_bound": str(lower_bound),
            "target": str(target),
            "target_margin": str(margin),
        }
    )

report = {
    "status": "PASS",
    "arithmetic": "exact rational arithmetic and exact polynomial remainder",
    "kappa_factorization_remainder": "0",
    "Z_factorization_remainder": "0",
    "rows": rows,
}
destination = Path(__file__).with_name("translated_canonical_checks.json")
destination.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
