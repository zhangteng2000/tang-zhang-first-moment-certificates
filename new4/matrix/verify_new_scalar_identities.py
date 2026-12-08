#!/usr/bin/env python3
"""Exact symbolic identities used by the new general moment bounds.

This checks identities, critical points, and endpoint signs. The compactness,
KKT, convexity, and closed-cover arguments are mathematical proofs given in
the companion TeX files; this script does not purport to automate them.
"""
import json,hashlib
from pathlib import Path
import sympy as sp
r,theta,A=sp.symbols('r theta A',positive=True)
z,c=sp.symbols('z c',positive=True)
N,s,t=sp.symbols('N s t',positive=True)
checks=[]
def zero(name,expression):
 assert sp.cancel(sp.simplify(expression))==0,name
 checks.append(name)
f=sp.log(1+theta*r*r);g=r*r/(1+theta*r*r);zz=theta*r*r
zero('log third derivative',sp.diff(f,r,3)-4*theta**2*r*(zz-3)/(1+zz)**3)
zero('resolvent third derivative',sp.diff(g,r,3)-24*theta*r*(zz-1)/(1+zz)**4)
zero('log second derivative',sp.diff(f,r,2)-2*theta*(1-zz)/(1+zz)**2)
zero('resolvent second derivative',sp.diff(g,r,2)-2*(1-3*zz)/(1+zz)**3)
zero('log curvature derivative',sp.diff((1-z)/(1+z)**2,z)-(z-3)/(1+z)**3)
zero('resolvent curvature derivative',sp.diff((1-3*z)/(1+z)**3,z)-6*(z-1)/(1+z)**4)
q=(z*z+(c-2)*z-c-3)/(1+z)**4
zero('joint third derivative',sp.diff(f+g/A,r,3)/(24*r)-theta**2/6*q.subs({z:zz,c:6/(A*theta)}))
crit=-2*z*z+(8-3*c)*z+5*c+10
zero('joint critical-point numerator',sp.diff(q,z)*(1+z)**5-crit)
zero('joint lower critical endpoint',crit.subs(z,sp.Rational(5,3))-sp.Rational(160,9))
zero('joint upper critical endpoint',crit.subs(z,5)+10*c)
zero('joint positive test value',(q.subs(z,5)*(1+5)**4)-(12+4*c))
disc=9*c*c-8*c+144
zero('positive rationalization denominator',disc-(3*c-8)**2-(40*c+80))
zero('log correction constant',((z-3)/(6*(1+z)**3)).subs(z,5)-sp.Rational(1,648))
zero('resolvent correction constant',((z-1)/(1+z)**4).subs(z,sp.Rational(5,3))-sp.Rational(27,2048))
L=s-t;H=s+(N-1)*t
poly=-(N-2)*(s+theta*L*H)+(1+theta*L)*((N-2)*s-2*(N-1)*t)
zero('canonical weighted variance derivative',poly+(N-1)*t*(2+N*theta*L))
m,S,d=sp.symbols('m S d',positive=True)
alpha=S/m-(m-1)*d;beta=S/m+d
zero('finite reference first moment',alpha+(m-1)*beta-S)
zero('finite reference second moment',alpha**2+(m-1)*beta**2-(S*S/m+m*(m-1)*d*d))
# Algebra behind the second-order time-panel rule.
h,R0=sp.symbols('h R0',positive=True);G=sp.Function('G')
b=(1-t+t/h)*G(h*t)-t*R0/h
zero('panel first derivative',sp.diff(b,t)-(((1-h)*G(h*t)-R0)/h+(h+(1-h)*t)*sp.Subs(sp.diff(G(z),z),z,h*t)))
zero('panel second derivative',sp.diff(b,t,2)-(2*(1-h)*sp.Subs(sp.diff(G(z),z),z,h*t)+(1-t+t/h)*h*h*sp.Subs(sp.diff(G(z),z,2),z,h*t)))
result={'status':'ALL_EXACT_IDENTITIES_VERIFIED','checks':checks,'sympy_version':sp.__version__,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':__doc__}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'status':result['status'],'count':len(checks),'source_sha256':result['source_sha256']},indent=2))
