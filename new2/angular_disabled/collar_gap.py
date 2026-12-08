#!/usr/bin/env python3
"""One exact rational consequence of the analytic Newton gap theorem.

The theorem applies to N>=20 and epsilon=N(1-a)<=7/100.  No numerical
integration, logarithms, square roots, interval arithmetic, iteration,
or subdivision occurs here.  Fractions preserve every input endpoint.
"""
from fractions import Fraction as F
from math import ceil, floor


class I:
    """Endpoint holder for compatibility with the native replay wrapper."""
    __slots__ = ('l', 'h')
    def __init__(self, lo, hi=None):
        if hasattr(lo, 'l') and hasattr(lo, 'h'):
            if hi is not None:
                raise ValueError('duplicate interval endpoints')
            lo, hi = lo.l, lo.h
        self.l = F(lo)
        self.h = self.l if hi is None else F(hi)
        if self.l > self.h:
            raise ValueError('reversed interval')

    def __rsub__(self, scalar):
        scalar = F(scalar)
        return I(scalar-self.h, scalar-self.l)


def gap_bound(N, epsilon, b):
    """Upper bound Phi_N(epsilon,b) for the necessary normalized gap."""
    f = 1/(3-12*epsilon-F(3,5)*epsilon**2)
    ratio = F(N-1, N-2)
    ratio2 = F((N-1)**2, N*(N-2))
    return epsilon*(
        f*(10+F(24,N-2)+F(2,N))
        +12*f**2*ratio*(1+7*epsilon)*b
        +4*f**3*ratio2*epsilon**2*b**2)


def excludes(N, delta_upper, second_moment_lower, second_moment_upper=None):
    N = F(N)
    if N.denominator != 1 or N < 20:
        return False, 'outside degree range', None
    N = int(N)
    delta = F(delta_upper)
    epsilon = N*delta
    if epsilon < 0 or epsilon > F(7,100):
        return False, 'outside analytic collar', None
    s = max(F(second_moment_lower), F(11,10)*(1-epsilon)**2, F(1))
    s_upper = F(N+3,4)
    if second_moment_upper is not None:
        s_upper = min(s_upper, F(second_moment_upper))
    if s > s_upper:
        return True, 'second moment range', s-s_upper
    b = 1-4*(s-1)/(N-1)
    if b <= 0:
        return True, 'positive critical second coefficient', -b
    margin = 1-b-gap_bound(N, epsilon, b)
    return margin >= 0, 'analytic Newton gap', margin


def test(N, a, s, delta=None, x=None):
    """Compatibility entry point; all endpoints must be exact rationals."""
    N, a, s = map(I, (N, a, s))
    if a.l <= 0 or a.h > 1 or ceil(N.l)>floor(N.h):
        return False, 'outside hypotheses', None
    # The degree is integral.  Check every integer in a native degree band.
    # delta=1-a is exact; derive its upper endpoint from the radius box.
    margins = []
    for degree in range(ceil(N.l), floor(N.h)+1):
        passed, method, margin = excludes(degree, 1-a.l, s.l, s.h)
        if not passed:
            return False, method, margin
        margins.append(margin)
    return True, 'analytic Newton gap', min(margins)
