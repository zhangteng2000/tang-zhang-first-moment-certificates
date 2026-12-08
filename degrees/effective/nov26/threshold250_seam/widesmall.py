from math import exp,sqrt,inf
N=250
from math import log
def kernel(a0,a1,y0,y1,cap=.25,g=0):
    H=sqrt(N/y1);A=a0*H
    D=max(.55,sqrt(max(0,1-y1))/a1,sqrt(max(0,1-8/A)))
    Dhi=sqrt(1-y0)/a0
    if D>Dhi: return(20,)
    so=4
    for dl,sc in [(.9,3.2),(1.,3.),(1.2,2.7),(1.4,2.4),(1.6,2.2)]:
        if D>=dl:so=sc
    for _ in range(3):
        D=max(D,sqrt(max(0,1-2*so/A)))
        if D>Dhi:return (20,)
        for dl,sc in [(.7,3.91),(.725,3.77),(.75,3.65),(.775,3.55),(.8,3.45),(.825,3.36),(.85,3.28),(.875,3.21),(.8875,3.17),(.9,3.14),(.9125,3.11),(.925,3.08),(.9375,3.05),(.95,3.02),(.9625,2.99),(.975,2.97),(.9875,2.94),(1,2.92),(1.025,2.87),(1.05,2.83),(1.1,2.74),(1.2,2.7)]:
            if D>=dl:so=min(so,sc)
    eta=8/(3*D*H); b=2*so*(1+eta)/(a0*sqrt(N))
    def pol(k):
        x0=sqrt(y0);x1=sqrt(y1)
        x=min(x1,max(x0,b/(2*k))) if k>0 else x1
        return (k*x-b)*x
    co0=pol(1)-(1+eta)*cap**2
    if a1<1:
        h=(1+eta)/(N*(1-a1)**2)
        co0=max(co0,pol(1-h))
    gap=co0*(.85/Dhi**2 if co0>0 else 3/D**2)+a0**2*(1-4/(A*D))
    d=cap/a0
    if a1<1:d=min(d,1/((1-a1)*H))
    def tail(z,t):
        if t==inf:return 0
        return exp(-z*t)*(t/z+1/z**2+D*(t*t/z+2*t/z**2+2/z**3))
    pts=[j/8 for j in range(65)]+[9,10,11,12,14,16,18,20,24,30,inf]
    err=0
    for t,t2 in zip(pts,pts[1:]):
        s=0 if t2==inf else max(.30 if y0>.4 else 0,1-t2/A)/(1+d*t2)**2
        z=D+so*s*(1+g*s*t+4*(g*s*t)**2/3)
        err+=tail(z,t)-tail(z,t2)
    if y0>.4:
        E=3.2*log(N)+1;den=1+.30*a1
        err+=a1**2*N/y0*den/(2*E)*exp(-.49*E/den)
    return(gap-err,gap,err,D,A,co0)
