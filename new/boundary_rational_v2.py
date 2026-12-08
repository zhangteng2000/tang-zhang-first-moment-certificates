#!/usr/bin/env python3
"""Check explicit analytic boundary inclusion using only rational arithmetic.

The theorem, proved in Appendix B of the revised article, excludes every
exact-level interior configuration with N>=20 satisfying
    N*delta <= 1/100,
    6*N*(N-1)*delta <= 4*(s-1).
This script only verifies inclusion of the original closed boundary boxes
in that explicit analytic region. It does not evaluate intervals, roots,
logarithms, integrals, Newton errors, or recursively subdivide boxes.
"""
from fractions import Fraction
import argparse
import json
from pathlib import Path


def excludes(N, delta_upper, second_moment_lower):
    """Return (excluded, margins) for an enclosing scalar box."""
    N = int(N)
    delta = Fraction(delta_upper)
    s = Fraction(second_moment_lower)
    if N < 20 or delta < 0 or delta >= 1 or s < 1:
        return False, None
    margins = (1-100*N*delta, 4*(s-1)-6*N*(N-1)*delta)
    return min(margins) >= 0, margins


def check(inputs):
    margins = []
    failures = []
    for index, row in enumerate(inputs):
        N = row['N']
        delta = Fraction(1, 2**row['exponent'])
        ok, gap = excludes(N, delta, Fraction(row['s'][0]))
        if ok:
            margins.append(gap)
        else:
            failures.append(index)
    result = {
        'theorem': 'N>=20; N*delta<=1/100; 6*N*(N-1)*delta<=4*(s-1)',
        'boxes': len(inputs),
        'passed': len(margins),
        'failed_indices': failures,
        'degrees': len({row['N']+1 for row in inputs}),
        'subdivisions': 0,
    }
    if margins:
        result['minimum_epsilon_margin'] = str(min(x[0] for x in margins))
        result['minimum_gap_margin'] = str(min(x[1] for x in margins))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = check(json.loads(args.input.read_text()))
    encoded = json.dumps(result, indent=2)+'\n'
    if args.output:
        args.output.write_text(encoded)
    print(encoded, end='')
    raise SystemExit(bool(result['failed_indices']))


if __name__ == '__main__':
    main()
