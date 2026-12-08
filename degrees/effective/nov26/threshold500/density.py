from math import exp,expm1,sqrt
def pair(m0,m1,H,a0,Dlo=None):
    A=a0*H
    if Dlo is None:Dlo=sqrt(1-8/A)
    p=max(0,m0-1/H); q=min(1,m1/(a0*Dlo));r=min(1,sqrt(1-m0*m0)/(a0*Dlo));B=Dlo*H;C=A*Dlo
    def iup(z):
        w=sqrt(1-z*z);return (z+3*w)/(z+w)**3
    up=max(iup(p),iup(q))
    pts=[.08,.20,.35,.5,.75,1,1.25,1.5,2,2.5,3,4,5,6,7,8]
    total=0.
    for l,h in zip(pts,pts[1:]):
        if h>C:break
        rat=min((1+p*u)/(1+r*u) for u in [l,h]);f=a0*min(u*(1-u/C)/(1+q*u)**2 for u in [l,h])
        alp=(1-p*p)/(2*(1-h*.52/B)); k=q+alp*(l+h)
        mom=exp(alp*l*h)/k**2*((1+k*l)*exp(-k*l)-(1+k*h)*exp(-k*h))
        total+=mom*rat*(-expm1(-3.1*f))/3.1
    return (1-m1*m1)*total/up,2/A
def bounds(n,m):
    a=1-(8/m+2/m**2)/n; H=n/(8+2/m);return H,a
