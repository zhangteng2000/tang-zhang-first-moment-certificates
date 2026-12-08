"""An exact counterexample to the nonuniform-vector operator relaxation.

This is not a polynomial counterexample. Every certification computation
uses integer or Fraction arithmetic. Decimal root centers are candidates
only; the checker proves one zero in each circle by Rouche's theorem.
"""
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import json


class C:
    def __init__(self, real=0, imag=0):
        self.r, self.i = F(real), F(imag)

    def __add__(self, other):
        other = other if isinstance(other, C) else C(other)
        return C(self.r + other.r, self.i + other.i)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.r, -self.i)

    def __sub__(self, other):
        return self + (-other if isinstance(other, C) else -C(other))

    def __mul__(self, other):
        other = other if isinstance(other, C) else C(other)
        return C(self.r * other.r - self.i * other.i,
                 self.r * other.i + self.i * other.r)

    __rmul__ = __mul__

    def inverse(self):
        denominator = self.r**2 + self.i**2
        return C(self.r / denominator, -self.i / denominator)

    def __pow__(self, exponent):
        result = C(1)
        for _ in range(exponent):
            result = result * self
        return result

    def upper(self):
        return abs(self.r) + abs(self.i)

    def lower(self):
        return max(abs(self.r), abs(self.i))

    def norm_square(self):
        return self.r**2 + self.i**2


def multiply(p, q):
    result = [C() for _ in range(len(p) + len(q) - 1)]
    for i, u in enumerate(p):
        for j, v in enumerate(q):
            result[i + j] = result[i + j] + u * v
    return result


def root_product(values):
    result = [C(1)]
    for v in values:
        result = multiply(result, [-v, C(1)])
    return result


N, a = 5, F(9, 10)
cayley = [F(-781, 250), F(-747, 1000), F(129, 200),
          F(47491, 1000), F(256, 125)]
weights = [F(9491, 10000), F(539, 400), F(5651, 5000),
           F(229, 400), F(10007, 10000)]
assert sum(weights) == N and min(weights) > 0
assert any(w != 1 for w in weights)
unitary_points = [C((1 - t*t) / (1 + t*t), 2*t / (1 + t*t))
                  for t in cayley]
assert all(z.norm_square() == 1 for z in unitary_points)
d = [(C(a) - z).inverse() for z in unitary_points]

# Characteristic polynomial of diag(d) (I + 1 weights^T), which is
# similar to diag(d) (I + v v*) for v_i = sqrt(weights_i).
p = root_product(d)
for j in range(N):
    deleted = root_product([d[i] for i in range(N) if i != j])
    multiplier = weights[j] * d[j]
    for k, coefficient in enumerate(deleted):
        p[k] = p[k] - multiplier * coefficient
assert p[-1].r == 1 and p[-1].i == 0

centers = [
    C("0.6074353457", "-0.0287914492"),
    C("0.9557782298", "0.1064903431"),
    C("1.0662325479", "-0.0379746380"),
    C("1.0963466352", "0.1935612959"),
    C("1.2472446226", "0.0655400305"),
]
radius = F(1, 10**7)
rows = []
norm_upper_total = F(0)
scale = 10**9
for center in centers:
    translated = [sum((p[k] * comb(k, j) * center**(k-j)
                       for k in range(j, N + 1)), C())
                  for j in range(N + 1)]
    linear_lower = translated[1].lower() * radius
    remainder_upper = translated[0].upper() + sum(
        (translated[j].upper() * radius**j for j in range(2, N + 1)), F(0)
    )
    assert linear_lower > remainder_upper
    square = center.norm_square()
    ceiling = isqrt(square.numerator * scale**2 // square.denominator)
    if F(ceiling**2, scale**2) < square:
        ceiling += 1
    center_norm_upper = F(ceiling, scale)
    assert center_norm_upper**2 >= square
    norm_upper_total += center_norm_upper + radius
    rows.append({
        "center": [str(center.r), str(center.i)],
        "radius": str(radius),
        "Rouche_ratio_upper": str(remainder_upper / linear_lower),
        "center_norm_upper": str(center_norm_upper),
    })

for i in range(N):
    for j in range(i):
        assert (centers[i] - centers[j]).lower() > 2 * radius
assert norm_upper_total < N

result = {
    "status": "PASS",
    "scope": "Nonuniform-vector unitary relaxation only; not polynomial data",
    "N": N,
    "a": str(a),
    "Cayley_parameters": list(map(str, cayley)),
    "weights_sum_N": list(map(str, weights)),
    "all_unitary_point_norm_squares": "exactly 1",
    "root_disks": rows,
    "eigenvalue_modulus_sum_upper": str(norm_upper_total),
    "margin_below_N": str(F(N) - norm_upper_total),
}
destination = Path(__file__).with_name("nonuniform_unitary_obstruction.json")
destination.write_text(json.dumps(result, indent=2) + "\n")
print("PASS: five disjoint Rouche disks, exact unitary points, exact positive weights")
print("sum of eigenvalue moduli <", norm_upper_total, "<", N)
print("exact margin:", F(N) - norm_upper_total)
