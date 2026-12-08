from math import exp,expm1,sqrt,log
N0=200; N1=250;E0=3.2*log(N0)+1
def upper(a0,a1,el,eh):
    # el,eh are proportions of E0(n); E >= 2.5
    emin=max(2.5,el*E0)
    if eh*(3.2*log(N1)+1)<emin:return 0
    eN=eh*E0/N0
    hc=1+(eh+.18)**2*E0**2/N0
    s0=a0*a0*N0;s1=a1*a1*N1
    def binint(v,lo,hi):
        if not v>0:return 10**20
        def one(s):
            k=v*s
            return ((1+k*lo)*exp(-k*lo)-(1+k*hi)*exp(-k*hi))/(v*k)
        if v*s0*lo>=1:return one(s0)
        if v*s1*hi<=1:return one(s1)
        return min(s1*(hi*hi-lo*lo)/2,(hi-lo)/(exp(1)*v))
    S=0
    for j in range(80):
        lo=j/80;hi=(j+1)/80; den=1+a1*(1-lo);cv=lo**2/den
        ku2=max(4*v-3*v*v for v in [lo,hi,min(hi,max(lo,2/3))])
        kp=8/3*(1/a0**2+1)
        kn=2*(1/a0**2-1+ku2)/(1-hi*a1/(1+a1))**2
        v=(1-hi)/2*(1-1/N0-max(kp,kn)*eN)
        ga=.5*(1-(8/3)*eN/a0**2-hc*hi)
        b1=exp(.5)*binint(ga,lo,hi)
        b2=(1+a1)*exp(-cv*emin)*binint(v,lo,hi)
        vback=lo/2*(1-1/N0-max(kp,kn)*eN)
        if vback>0:
            sstar=s1 if j==79 else min(s1,max(s0,log((1-lo)/(1-hi))/(vback*(hi-lo))))
            b2=min(b2,(1+a1)*exp(-cv*emin)*hi*(exp(-vback*sstar*(1-hi))-exp(-vback*sstar*(1-lo)))/vback)
        rad=s1*den/(2*emin)*(exp(-emin*lo**2/den)-exp(-emin*hi**2/den))
        S+=hc*min(b1,b2,rad)
    return S+2*exp(-emin)
def boxes(a0,a1,p,q,level,out):
    c=upper(a0,a1,p,q)
    if c<.98:out.append((a0,a1,p,q,c));return
    if level>=12:print('failed',a0,a1,p,q,c);return
    am=(a0+a1)/2;m=(p+q)/2
    la=[(a0,am,p,q),(am,a1,p,q)];ly=[(a0,a1,p,m),(a0,a1,m,q)]
    for x in min([la,ly],key=lambda x:max(upper(*v) for v in x)):boxes(*x,level+1,out)
if __name__=='__main__':
 x=[];boxes(.5,1,0,1,0,x);print(len(x))
 for row in x:print(*[round(i,5) for i in row])
