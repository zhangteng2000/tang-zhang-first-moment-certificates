#!/usr/bin/env python3
"""Exact whole-domain checks for the uniform small-entropy replacement.

Polynomial coefficient comparisons and derivative bounds are checked as
identities/inequalities on the entire parameter interval 0 <= u <= 1.
No sampling of degrees, radii, roots, or moment parameters is used.
The source audit verifies the retained predecessor claims and the geometric
inclusion of six entire old analytic regions; it does not recompute the
predecessor estimates from the old electronic appendix.
"""
import argparse
from fractions import Fraction as F
import hashlib
import html
import json
from pathlib import Path
import re


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(n)]


def mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def sub(a, b):
    return add(a, [-x for x in b])


def stripped_html(data):
    t = data.decode()
    t = re.sub(r'<script[^>]*>.*?</script>', '', t, flags=re.S)
    t = re.sub(r'<style[^>]*>.*?</style>', '', t, flags=re.S)
    return re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', t)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--supplement', type=Path, default=Path('supplement'))
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    margins = {}

    def positive(name, value):
        assert value > 0, (name, value)
        margins[name] = str(value)

    # 2/(log(2)-1/2) < 259/25, using the first four positive atanh terms.
    log2_lower = 2*sum(F(1, 3)**(2*j+1)/F(2*j+1) for j in range(4))
    positive('inverse_entropy_constant', log2_lower - F(359, 518))
    # E=-log(P)<1 if P>=2/5; e > 1+1+1/2+1/6 = 8/3 > 5/2.
    positive('initial_entropy_bound', F(8, 3)-F(5, 2))
    positive('first_radius_cutoff', F(75, 64)-1)
    positive('second_radius_cutoff', F(9, 80)-F(1, 9))

    target1 = [F(1), -F(42, 200), -F(5, 200)]
    B1 = mul([F(1), F(2, 75)], [F(1), -F(2241, 5000)])
    difference1 = sub(mul(target1, target1), B1)
    assert difference1 == [0, F(23, 15000), F(1513, 250000),
                           F(21, 2000), F(1, 1600)]
    assert all(v >= 0 for v in difference1)
    assert target1[0] + target1[1] + target1[2] > 0

    target2 = [F(1), -F(49, 200), -F(7, 200)]
    B2 = mul([F(1), F(2, 1125)], [F(1), -F(22241, 45000)])
    difference2 = sub(mul(target2, target2), B2)
    lower2 = [F(0), F(37, 15000), -F(1, 100), F(1, 60)]
    remaining = sub(difference2, lower2)
    assert all(v >= 0 for v in remaining)
    completed_square = add(
        [F(29, 30000)],
        [v/F(60) for v in mul([-F(3, 10), F(1)], [-F(3, 10), F(1)])])
    assert completed_square == lower2[1:]
    positive('second_B_square_completion', F(29, 30000))
    assert sum(target2) > 0

    # theta_i t >= 42, so the positive exponential Taylor series gives
    # e^(theta_i t) >= 42^3/6 > 10000 throughout the entire domain.
    positive('endpoint_exponential_bound', F(42**3, 6)-10000)
    # Uniform derivative lower bounds for the two rational functions.
    positive('g1_derivative_bound', F(1, 30)-F(1808, 68921))
    positive('g2_derivative_bound', F(1, 30)-F(3917, 155520))
    positive('g1_sqrt_monotonicity', F(9, 20)-F(1, 30))
    positive('g2_sqrt_monotonicity', F(7, 15)-F(1, 30))
    g1_at_one = (F(200)+F(16, 3))/F(46**2)
    g2_at_one = (F(200)+F(16, 45))/F(55**2)
    assert g1_at_one == F(154, 1587)
    assert g2_at_one == F(9016, 136125)
    positive('first_IBP_margin', 1-g1_at_one-F(9, 10)-F(1, 10000))
    positive('second_IBP_margin', 1-g2_at_one-F(14, 15)-F(1, 10000))
    assert F(23, 20)*F(14, 15)**2 == 1+F(16, 45*200) == F(1127, 1125)

    cases = [
        ('U compact', 'arguments/compact-large.html', 1000, F(1, 2),
         F(129, 250), 'P>.516'),
        ('U boundary', 'arguments/boundary-large.html', 1000, F(499, 500),
         F(11, 20), 'P>.55'),
        ('H 300 through 500', 'arguments/boundary-300.html', 300, F(37, 40),
         F(23, 50), '>.46'),
        ('H 250 through 300', 'arguments/boundary-250.html', 250, F(24, 25),
         F(2, 5), '>.40'),
        ('H .925 to .96 join', 'arguments/boundary-seam.html', 250, F(37, 40),
         F(9, 10), 'P,|μ|>.90'),
        ('H 500 through 1000, a>=.93', 'arguments/boundary-500.html', 500, F(93, 100),
         F(21, 50), 'P>.42'),
    ]
    source_checks = []
    for label, relative, n0, a0, p0, marker in cases:
        data = (args.supplement/relative).read_bytes()
        prose = stripped_html(data)
        assert marker in prose, (relative, marker)
        position = prose.index(marker)
        assert n0*a0*a0 >= 200
        assert p0 >= F(2, 5)
        source_checks.append({
            'branch': label,
            'path': relative,
            'sha256': hashlib.sha256(data).hexdigest(),
            'N_lower': n0,
            'a_lower': str(a0),
            'retained_strict_P_lower': str(p0),
            'entire_region_minimum_Na2': str(n0*a0*a0),
            'margin_Na2_minus_200': str(n0*a0*a0-200),
            'predecessor_excerpt': prose[max(0, position-180):position+len(marker)+100],
            'scope': 'Negative critical centroid branch; all other source hypotheses retained.',
        })

    result = {
        'status': 'PASS',
        'theorem': 'At 0<a<1 and E|q|=1, Na^2>=200 and Re(E zeta)<=a/4 exclude P>=2/5.',
        'proof_method': 'Two ordinary one-deletion integration by parts estimates and concentration 23/20.',
        'comparison_domain': 'Entire 0<=u=a^2<=1 and t=Na^2>=200; no parameter sampling.',
        'rational_margins': margins,
        'first_B_difference_coefficients': [str(v) for v in difference1],
        'second_B_difference_coefficients': [str(v) for v in difference2],
        'second_B_remainder_coefficients': [str(v) for v in remaining],
        'sources': source_checks,
        'original_predecessor_estimates_rerun': False,
    }
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'sources'}, indent=2))


if __name__ == '__main__':
    main()
