"""Exact scalar checks for the uniform inner-tail corollary."""
from fractions import Fraction as F
N=1400
assert F(11,80)*N > 1
assert F(72,11)*(F(29,40)*N)**2/(F(11,80)*N-1)**3 < F(97,100)
assert F(11,80)*F(1,10)*N == F(77,4) and F(77,4)>19
assert F(40,11)*F(1,2**19)<F(1,1000)
assert F(143,4000)*N == F(1001,20) and F(1001,20)>50
assert F(6400,121)*F(1,2**50) < F(1,1000)
assert F(1,1000)+F(97,100)+F(1,1000) == F(243,250) < 1
assert F(1,10)*(F(3,4)-F(1,10)) == F(13,200)
assert F(1,2)*(F(3,4)-F(1,2)) > F(13,200)
print('PASS: all exact scalar checks; relative error ceiling 243/250 < 1')
