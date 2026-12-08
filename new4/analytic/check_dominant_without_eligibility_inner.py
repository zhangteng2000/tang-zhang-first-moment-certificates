"""Exact scalar and polynomial checks for the all-degree a<=.9 supplement."""
from fractions import Fraction as F
import sympy as sp
p0,H0,w0,eps=F(983,1000),F(31,2),F(1,30),F(1,125)
C=F(9,25); c0=F(10,9); c1=c0-(F(10,9)+F(20,19))*C*F(1,6)
def fun(c):return 2*w0/(c*(c*c*(1-w0)-w0))
assert F(13,70)**2>F(1,29)
assert F(1,6)+F(13,70)<C
assert c1>0 and c1*c1*(1-w0)>w0
assert fun(c0)<F(13,250)
assert fun(c1)<F(19,250)
D1=1-w0/(c1*c1*(1-w0))
assert 1-F(37,36)*F(19,250)>0
assert F(9,10)*eps/(p0*H0*D1)<F(1,1000)
assert F(6,125)-F(243,500)**2/F(37,5)>F(2,125)>F(1,1000)
y=sp.symbols('y'); Q=sp.Rational
expr=sp.expand((1-Q(9,25)*y)*(1+2*y*y-(1+y*y)*(Q(13,250)+Q(18,125)*y))-Q(9,10))
assert expr==Q(6,125)-Q(3033,6250)*y+Q(12499,6250)*y*y-Q(5283,6250)*y**3+Q(162,3125)*y**4
assert Q(3033,6250)<Q(243,500)
assert Q(12499,6250)-Q(5283,6250)/6>Q(37,20)
print('PASS: all exact comparisons and the polynomial identity; final lower > .016, endpoint < .001')
