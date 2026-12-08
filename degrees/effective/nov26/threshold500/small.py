from math import exp,sqrt,inf
N=500
from math import log
def kernel(a0,a1,y0,y1,cap=.25):
    H=sqrt(N/y1);A=a0*H
    D=max(.65,sqrt(max(0,1-y1))/a1,sqrt(max(0,1-8/A)))
    Dhi=sqrt(1-y0)/a0
    if D>Dhi: return(20,)
    so=4
    for dl,sc in [(.9,3.2),(1.,3.),(1.2,2.7),(1.4,2.4),(1.6,2.2)]:
        if D>=dl:so=sc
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
    pts=[0,.5,1,1.5,2,3,4,5,6,8,10,12,16,20,inf]
    err=0
    for t,t2 in zip(pts,pts[1:]):
        s=0 if t2==inf else max(.30 if y0>.4 else 0,1-t2/A)/(1+d*t2)**2
        z=D+so*s
        err+=tail(z,t)-tail(z,t2)
    if y0>.4:
        E=3.2*log(N)+1;den=1+.30*a1
        err+=a1**2*N/y0*den/(2*E)*exp(-.49*E/den)
    return(gap-err,gap,err,D,A,co0)
