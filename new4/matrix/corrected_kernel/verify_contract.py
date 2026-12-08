"""Independent exact-rational / 128-bit MPFR audit of every removed shell.

This verifies the claimed contraction geometrically. It does not duplicate
the C++ binary-search choices or require identical rounded endpoints.
"""
from fractions import Fraction as F
import gmpy2 as gp

from checker_quartic_correction import concentration_fraction


class D:
    __slots__ = ('l', 'h')
    precision = 128

    def __init__(self, lo, hi=None):
        if isinstance(lo, D):
            self.l, self.h = lo.l, lo.h
            return
        def exact(value):
            if isinstance(value, F):
                return gp.mpq(value.numerator, value.denominator)
            return value
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            self.l = gp.mpfr(exact(lo))
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            self.h = gp.mpfr(exact(lo if hi is None else hi))
        assert self.l <= self.h

    @classmethod
    def endpoints(cls, lo, hi):
        result = object.__new__(cls)
        result.l, result.h = lo, hi
        assert lo <= hi
        return result

    def __add__(self, other):
        other = D(other)
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            lo = self.l + other.l
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            hi = self.h + other.h
        return self.endpoints(lo, hi)

    __radd__ = __add__

    def __neg__(self):
        # MPFR unary negation also observes the active context precision.
        # At the operand precision it is exact; the default 53-bit context
        # would silently narrow a previously computed 128-bit enclosure.
        with gp.context(gp.get_context(), precision=self.precision):
            return self.endpoints(-self.h, -self.l)

    def __sub__(self, other):
        return self + -D(other)

    def __rsub__(self, other):
        return D(other) + -self

    def __mul__(self, other):
        other = D(other)
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            lo = min(self.l*other.l, self.l*other.h, self.h*other.l, self.h*other.h)
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            hi = max(self.l*other.l, self.l*other.h, self.h*other.l, self.h*other.h)
        return self.endpoints(lo, hi)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = D(other)
        assert not other.l <= 0 <= other.h
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            lo = 1 / other.h
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            hi = 1 / other.l
        return self * self.endpoints(lo, hi)

    def __rtruediv__(self, other):
        return D(other) / self

    def sq(self):
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            lo = gp.mpfr(0) if self.l <= 0 <= self.h else min(self.l*self.l, self.h*self.h)
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            hi = max(self.l*self.l, self.h*self.h)
        return self.endpoints(lo, hi)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        result, base = D(1), self
        while n:
            if n & 1:
                result = result * base
            n //= 2
            if n:
                base = base.sq()
        return result

    def log(self):
        assert self.l > 0
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundDown):
            lo = gp.log(self.l)
        with gp.context(gp.get_context(), precision=self.precision, round=gp.RoundUp):
            hi = gp.log(self.h)
        return self.endpoints(lo, hi)


def reflected_gap(N, a, s, x):
    """Only the sign of the returned interval is used."""
    a, s, x = D(a), D(s), D(x)
    s, x = D(s.h), D(x.h)
    h = 1-a.sq()
    d = a.sq()+2*a*h*x+h.sq()*s
    refl = 1+N*h*(1-a*x/2)
    da = 2*a+2*x*(1-3*a.sq())-4*a*h*s
    la = N*(-2*a+(3*a.sq()-1)*x/2)
    derivative_sign = N*da*refl-2*d*la
    if derivative_sign.h < 0:
        a = D(a.l)
    elif derivative_sign.l > 0:
        a = D(a.h)
    h = 1-a.sq()
    d = a.sq()+2*a*h*x+h.sq()*s
    refl = 1+N*h*(1-a*x/2)
    return d**N-refl.sq()


def phase_gap(N, a, x):
    a, x = D(a), D(x)
    a, x = D(a.h), D(x.h)
    h = 1-a.sq()
    return (1+N*h*(1-a*x/2)).log()-N*a*(1+a)*x


def good(box):
    return all(box[j] <= box[j+1] for j in (0, 2, 4))


def collar(N, box):
    width = 1-box[0]
    return (box[0] >= 1-F(1, 20*N*N)
            or (N*width <= F(1, 100)
                and 6*N*(N-1)*width <= 4*(box[2]-1)))


def verify_contraction(N, raw_values, post_values, rule):
    raw, post = tuple(map(F, raw_values)), tuple(map(F, post_values))
    assert 20 <= N <= 79 and good(raw)
    assert all(raw[j] <= post[j] and post[j+1] <= raw[j+1] for j in (0, 2, 4))
    amin, smin = F(1667, 5000), F(21, 20)
    if rule == 1:
        assert raw[1] < amin or raw[3] < smin, 'invalid elementary rejection'
        return 'elementary'
    current = list(raw)
    current[0] = max(current[0], amin)
    current[2] = max(current[2], smin)
    current[4] = max(current[4], F(0))
    current[5] = min(current[5], F(1))
    if not good(current):
        return 'empty_initial_range'
    if rule == 2:
        assert collar(N, current), 'invalid collar rejection'
        return 'collar'
    current[1] = min(current[1], 1-F(1, 20*N*N))
    if not good(current):
        return 'empty_radius_range'
    assert post[1] >= current[1], 'unproved upper-a contraction'
    amax = current[1]
    smax = (N*amax*amax+1+F(2, N))/(1+amax)**2
    current[3] = min(current[3], smax)
    if not good(current):
        return 'empty_second_moment_range'
    assert post[3] >= current[3], 'unproved upper-s contraction'
    c = concentration_fraction(N)
    if post[5] < current[5]:
        assert post[5] >= 0 and post[5]**2*c >= current[3], 'unproved concentration contraction'
        current[5] = post[5]
    if not good(current):
        return 'empty_concentration_range'
    if rule == 3:
        raise AssertionError('trace rejects a nonempty elementary contraction')

    # The final lower-x boundary may have been produced by either monotone
    # reflection inequality. Check the entire deleted lower slab directly.
    if post[4] > current[4]:
        a, s, x = D(*current[:2]), D(*current[2:4]), D(post[4])
        assert (reflected_gap(N, a, s, x).h < 0
                or phase_gap(N, a, x).l > 0), 'unproved lower-x shell'
        current[4] = post[4]
    if not good(current):
        return 'empty_after_x_shell'
    if post[2] > current[2]:
        assert reflected_gap(N, D(*current[:2]), D(post[2]), D(current[5])).h < 0, 'unproved lower-s shell'
        current[2] = post[2]
    if not good(current):
        return 'empty_after_s_shell'
    if post[0] > current[0]:
        assert phase_gap(N, D(post[0]), D(current[5])).l > 0, 'unproved lower-a shell'
        current[0] = post[0]
    if not good(current):
        return 'empty_after_a_shell'
    assert all(post[j] <= current[j] <= current[j+1] <= post[j+1]
               for j in (0, 2, 4)), 'unverified contraction face'
    if rule == 4:
        assert (reflected_gap(N, D(*current[:2]), D(*current[2:4]), D(*current[4:6])).h < 0
                or phase_gap(N, D(*current[:2]), D(*current[4:6])).l > 0), 'unproved reflection rejection'
        return 'reflection_rejection'
    return 'verified_shells'
