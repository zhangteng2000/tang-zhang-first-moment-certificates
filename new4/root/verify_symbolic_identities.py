"""Independent exact algebra audit for the round-4 mathematical reductions.

No numerical examples, interval grids, or sampled degrees are used here.
This verifies identities only; the range and sign arguments are in the proofs.
"""
from pathlib import Path
from fractions import Fraction
import json
import sympy as sp

checks = []
def identity(name, expression):
    residual = sp.factor(sp.cancel(expression))
    assert residual == 0, (name, residual)
    checks.append({'name':name,'residual':'0'})

N,a,z = sp.symbols('N a z', real=True, nonzero=True)
g,gc,gp,gpc = sp.symbols('g gc gp gpc')
derivative = g+(z-a)*gp
reflected_conjugate = gc+(1/z-a)*gpc
operator = (N+1-N*a*z)*g-z*(1-a*z)*gp
operator_conjugate = (N+1-N*a/z)*gc-(1/z)*(1-a/z)*gpc
circle_factor = N+2+N*a*a-(N+1)*a*(z+1/z)
identity('circle Schur defect factorization',
         derivative*reflected_conjugate-operator*operator_conjugate
         -circle_factor*(z*gp*gc+gpc*g/z-N*g*gc))
Sa = (N+2+N*a*a)*z-(N+1)*a*(1+z*z)
identity('primitive operator identity', z*(1-a*z)*derivative+(z-a)*operator-Sa*g)

r,theta = sp.symbols('r theta', positive=True)
q = theta*r*r
identity('log third derivative', sp.diff(sp.log(1+theta*r*r),r,3)
         -4*theta**2*r*(q-3)/(1+q)**3)
identity('rational third derivative', sp.diff(r*r/(1+theta*r*r),r,3)
         -24*theta*r*(q-1)/(1+q)**4)
u = sp.symbols('u', nonnegative=True)
identity('log correction maximum derivative',
         sp.diff((u-3)/(1+u)**3,u)-(10-2*u)/(1+u)**4)
identity('sum correction maximum derivative',
         sp.diff((u-1)/(1+u)**4,u)-(5-3*u)/(1+u)**5)
assert sp.Rational(1,6)*(sp.Rational(5)-3)/(1+sp.Rational(5))**3 == sp.Rational(1,648)
assert (sp.Rational(5,3)-1)/(1+sp.Rational(5,3))**4 == sp.Rational(27,2048)
checks.append({'name':'both optimal global quartic constants','residual':'0'})

m,S,Q,t,ell = sp.symbols('m S Q t ell', positive=True)
small=S/m-(m-1)*t
large=S/m+t
identity('finite support first moment',small+(m-1)*large-S)
identity('finite support second moment',
         (small**2+(m-1)*large**2-Q).subs(t*t,(m*Q-S*S)/(m*m*(m-1))))

s,v = sp.symbols('s v', positive=True)
A=1+theta*(s-v)
B=s+theta*(s-v)*(s+(N-1)*v)
# Divide off the positive common factor before symbolic simplification.
identity('canonical weighted derivative',
         -(N-2)*theta*B+A*sp.diff(B,v)
         +(N-1)*theta*v*(2+N*theta*(s-v)))

e,t = sp.symbols('e t', positive=True)
aa=(1-e)/(1+e)
gamma=(1-t)/(1+t)
k=1+aa
d=1-aa*gamma
b=aa-gamma
beta=k*b/(1+gamma)
Delta=k*d/(1+gamma)
cap=N*aa/k
Z=(1-beta*cap)*(1+Delta*cap)-1
K=N*(1-aa)*d/(1+Delta*cap)
kap=k*(1+Z)*K/((beta+Delta)*Z*(1+K))
Kzero=2*(1+e)**2*(N+1+e)/((1-e)*(N*(1+4*e-e**2)+2*(1+e)**2))
eta=1+2*N*e*(1-e)/((1+e)*(1+(N+1)*e))
relation=(N+1+e)*t*t-e*(1+(N+1)*e)
num=sp.together(kap-Kzero*(1-eta*t)/(1-t)).as_numer_denom()[0]
identity('translated peak rational factorization',sp.rem(sp.Poly(num,t),sp.Poly(relation,t)).as_expr())
num2=sp.together(b*(1+N*d)-gamma*d).as_numer_denom()[0]
identity('Mobius parameter equation',sp.rem(sp.Poly(num2,t),sp.Poly(relation,t)).as_expr())

w=sp.symbols('w',positive=True)
c=sp.Rational(1600,1521)
x=c*w/(1-w)
Bfun=(3479+4000*w)/1053
Rfun=(1+Bfun*x+6*x*x)/(w*(1-x))
partial=1/w-sp.Rational(3200,507)/(1-w)+sp.Rational(63914960000,3286413)/(1521-3121*w)-sp.Rational(6400000,3286413)
identity('intermediate-charge partial fractions',Rfun-partial)
identity('square-root concavity formula on 0<w<1',sp.diff(sp.sqrt(w)*(1-w)**(-sp.Rational(1,2)),w,2)
         -(4*w-1)/(4*w**sp.Rational(3,2)*(1-w)**sp.Rational(5,2)))

T,zz=sp.symbols('T zz',positive=True)
cc=2*(5-T)*(1+T)/(3*T-5)
phi=lambda argument:(argument**2+(cc-2)*argument-cc-3)/(1+argument)**4
kap=sp.factor(phi(T))
identity('quantitative joint-curvature gap factorization',
         kap-phi(zz)-(zz-T)**2*(kap/(1+zz)**2
         +2*(1+T)*kap/(1+zz)**3+2*cc/((1+T)**2*(1+zz)**4)))

report={'status':'PASS','method':'exact symbolic polynomial and rational identities',
        'identities':checks,'count':len(checks),
        'scope':'Algebra audit only; analytic hypotheses and inequality directions separately reviewed.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
