"""Directed fixed-point evaluation of the explicit chord comparisons for N >= 1000."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'degrees/effective/nov26/threshold500'))
from audit import I, B, sqrt, exp, mn, mx
from fractions import Fraction

def pairs(s):
    v=[I(x) for x in s.split()]
    return zip(v,v[1:])

def report(tag,l,h,gain,cost,slack,yrange=None):
    if not gain>cost+I(slack):raise ArithmeticError((tag,float(l),float(h),float(gain),float(cost),slack))
    # Integer numerator and denominator preserve the direction of both bounds.
    yl,yh=tuple(format(float(t),'.6g') for t in yrange) if yrange else ('','')
    print(tag,format(float(l),'.6g'),format(float(h),'.6g'),yl,yh,Fraction(gain.lo,B),Fraction(cost.hi,B),sep='\t')

def coeff(u,v,mass,zlo,zhi,other,da,invD):
    ends=(u,v)
    ratio=mn((1+zlo*t)/(1+other*t) for t in ends)
    f=invD*mn(t*(1-t/da)/(1+zhi*t)**2 for t in ends)
    return mass*ratio*(1-exp(-4*f))/4

def compact():
    boxes=[('0.5','.625','0','.25'),('.625','.75','0','.25'),('.5','.75','.25','.5'),('.5','.75','.5','.75'),('.5','.75','.75','1'),('.75','.875','0','.5'),('.75','.875','.5','1'),('.875','.9375','0','1'),('.9375','1','0','.5'),('.9375','1','.5','1')]
    for row,(l,h,p,q) in enumerate(tuple(map(I,b)) for b in boxes):
        X=sqrt(1000/q);A=l*X
        d=mx(sqrt(1-q)/h,sqrt(mx(0,1-8/A)));e=sqrt(1-p)/l
        if d>e:
            if row!=9:raise ValueError(row)
            report('compact-empty',l,h,d,e,'0',(p,q)); continue
        theta=8/(3*d*X);b=8*(1+theta)/(l*sqrt(1000))
        def minimum(k):
            s=mn(sqrt(q),mx(sqrt(p),b/(2*k))) if k>I(0) else sqrt(q)
            return k*s**2-b*s
        c=minimum(I(1))-(1+theta)/16
        z=1/(4*l)
        if h<I(1):
            c=mx(c,minimum(1-(1+theta)/(1000*(1-h)**2)));z=mn(z,1/((1-h)*X))
        gain=(I('.90')*c/e**2 if c>I(0) else 3*c/d**2)+l**2*(1-4/(A*d))
        def primitive(k,t):
            return exp(-k*t)*(t/k+1/k**2+d*(t**2/k+2*t/k**2+2/k**3))
        ends=list(map(I,'0 .5 1 1.5 2 3 4 5 6 8 10 12 16 20'.split()))
        cost=primitive(d,ends[-1])
        for a,bnd in zip(ends,ends[1:]):
            k=d+4*mx(0,1-bnd/A)/(1+z*bnd)**2
            cost+=primitive(k,a)-primitive(k,bnd)
        report('compact-'+str(row+1),l,h,gain,cost,'.02',(p,q))
    for l,h in pairs('.25 .4 .45 .65 .75 .81 .85 .88'):
        small=l<I('.80')
        u,v,mass=map(I,('.5','5','.68') if small else ('.3','4.5','.785'))
        a=1-(8/l+2/l**2)/1000; X=1000/(8+2/l);d=sqrt(1-8/(a*X))
        g=(1-h**2)*coeff(u,v,mass,(l-1/X)*a,h/(a*d),mn(1,sqrt(1-l**2)/(a*d)),d*a*X,a)
        report('compact-radius',l,h,g,2/(a*X),'.0008')

def recursion(w0,w1,a,start):
    p=sqrt(1-w1);q=sqrt(1-w0);H=I(start);eps=I('1e-10');kap=None
    for _ in range(3):
        k=p-I('2.5')/H
        U=q*(1+(3/k**2+2*sqrt(w1)/k**3+6*w1/k**4)*w1)/(1-w1/k**2)+eps
        if w1<I('.07501'):
            for __ in range(3):
                kap=(2*U**2/k**3+eps)/(1-(1/k**2+2*U/k**3)*w1)
                U=mn(U,q+kap*w1+eps)
            kap=(2*U**2/k**3+eps)/(1-(1/k**2+2*U/k**3)*w1)
        H=mx(H,999/(2*(U+w1/(a*p))))
    return H,U,kap

def assigned_spike(a_,start,d_,den_,pair_,ell_):
    a,dmax,den,pair,ell=map(I,(a_,d_,den_,pair_,ell_));eps=I('1e-10')
    for lo,hi in pairs('.07 .08 .09 .105 .125 .15 .175 .2 .2256'):
        p=sqrt(1-hi);q=sqrt(1-lo);H,_,_=recursion(lo,hi,a,start)
        d=sqrt(1-8/(a*H));z=q/(a*d)
        gain=lo*coeff(I('.5'),I(5),I('.68'),(p-1/H)/dmax,z,sqrt(hi)/(a*d),d*a*H,1/dmax)
        report(a_+'-angular',lo,hi,gain,2/(a*H),'.00030' if a_=='.998' else '.000262')
    for lo,hi in pairs('.01 .014 .024 .04 .055 .07'):
        p=sqrt(1-hi);q=sqrt(1-lo);H,U,kap=recursion(lo,hi,a,start)
        g=2*p-3/H-kap*hi-eps;delta=2/H+kap*hi+eps;c=(q+sqrt(hi))/a
        alpha=hi/(2*a**2*(1-8*ell/H))
        term=(2-(2+c)*exp(-c))/c**3-alpha*(I(1)/5+6/c**4)-exp(-8*c)*(8*c+1)/c**2
        gain=lo*2*(1-8/(a*H))/(den+sqrt(2*delta))*term
        d=p-1/H;b=d-ell/H
        cost=2/(a*H)*(1/d**2+(1/b**2+pair/b**3)*(1/(a*H)+kap*hi+eps)/g)
        report(a_+'-single',lo,hi,gain,cost,'.001')
    H,U,kap=recursion(I(0),I('.01'),a,start)
    if not(H>I(483) and U<I('1.023') and kap<I('2.23')):raise ArithmeticError((start,H,U,kap))

def boundary():
    a=I('.998');d=I('.965');H=I(117);inv=1/I('1.003')
    for l,h in pairs('0 .1 .5 .75 .85 .88'):
        zlo=(l-1/H)*inv if l>I('.09') else -I('.502')/(d*H)
        gain=(1-h**2)*coeff(I('.5'),I(5),I('.68'),zlo,h/(a*d),mn(1,sqrt(1-l**2)/(a*d)),d*a*H,inv)
        report('boundary-radius',l,h,gain,2/(a*H),'.002')
    assigned_spike('.998',117,'1.003','2.003','2.01','.502')
    assigned_spike('.988',97,'1.013','2.013','2.03','.504')

if __name__=='__main__':
    print('comparison\tleft\tright\ty_min\ty_max\tlower\tupper')
    compact()
    boundary()
