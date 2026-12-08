from math import sqrt,exp,expm1
from widegiant import constants
from widesmall import kernel as smallkernel
N=250; floor_a=.925
def Btag(z):
    w=sqrt(max(0,1-z*z));return (z+3*w)/(z+w)**3
def kernel(l,h,y0,y1,others=False):
    qcap=(2/l+8)**2/N if l>0 else 1
    if l>.80:
        info=constants(1-h*h,1-l*l);U=info[1]
        qcap=min(qcap,N*(2*(U+(1-l*l)/(.948*l))/249)**2)
    if y0>qcap:return (20,)
    y1=min(y1,qcap);H=sqrt(N/y1)
    a=max(floor_a,1-1/(l*H)) if l>0 else floor_a
    # correct floor if eligibility of lower index started above fixed lower radius
    if a>.96:return (20,)
    A=a*H; d=max(.65,sqrt(1-y1)/.96,sqrt(max(0,1-8/A)));e=sqrt(1-y0)/a
    if d>e:return (20,)
    so=4
    for dl,sc in [(.7,3.91),(.725,3.77),(.75,3.65),(.775,3.55),(.8,3.45),(.825,3.36),(.85,3.28),(.875,3.21),(.8875,3.17),(.9,3.14),(.9125,3.11),(.925,3.08),(.9375,3.05),(.95,3.02),(.9625,2.99),(.975,2.97),(.9875,2.94),(1,2.92),(1.025,2.87),(1.05,2.83),(1.1,2.74),(1.2,2.7)]:
        if d>=dl:so=min(so,sc)
    for _ in range(3):
        d=max(d,sqrt(max(0,1-2*so/A)))
        if d>e:return (20,)
        for dl,sc in [(.7,3.91),(.725,3.77),(.75,3.65),(.775,3.55),(.8,3.45),(.825,3.36),(.85,3.28),(.875,3.21),(.8875,3.17),(.9,3.14),(.9125,3.11),(.925,3.08),(.9375,3.05),(.95,3.02),(.9625,2.99),(.975,2.97),(.9875,2.94),(1,2.92),(1.025,2.87),(1.05,2.83),(1.1,2.74),(1.2,2.7)]:
            if d>=dl:so=min(so,sc)
    if l>0 and y0>(2/l+2*so)**2/N:return (20,)
    C=max(d*A,H*sqrt(1-y1));X=max(d*H,C)
    def lw(ml,mh,subs=150):
        p0=(ml-1/H)/sqrt(1-y0) if ml>=1/H else -min(1/H/(1+a)/d,1/(a*H*d))
        p=p0;q=min(1,mh/sqrt(1-y1))
        if p>q or p>1:return 10,1
        r=min(1,sqrt(1-ml*ml)/sqrt(1-y1))
        up=max(Btag(p),Btag(q))
        strong=0
        if ml>.80:
            w=1-ml*ml
            if w<=.075:
                info=constants(1-mh*mh,w); strong=max(0,2*ml-3/H-info[-1]*w)
        g=max(strong,ml-1/(2*H)-(1-a)*sqrt(300/y0)*mh*mh) if y0>0 else strong
        cost=2/A
        if strong>0:cost=min(cost,2*mh/(A*a*strong))
        low=0
        for j in range(subs):
            lo=8*j/subs;hi=8*(j+1)/subs
            if hi>C:break
            ratio1=(1-mh*mh)*min((1+p*u)/(1+r*u) for u in [lo,hi])
            c=(1-hi/C)**2
            if p<0 or y0*p==0: v=hi
            else: v=min(hi,max(lo,sqrt((1-y0)*c*(1-p)/(y0*p))-1))
            ratio2=(1+p*v)*(y0+(1-y0)*c/(1+v))-mh*mh
            f=min(u*(1-u/C)/(1+q*u)**2 for u in [lo,hi])/e
            alp=(1-min(abs(p),abs(q))**2)/(2*(1-hi/(1+a)/X)) if p*q>0 else 1/(2*(1-hi/(1+a)/X))
            k=q+alp*(lo+hi)
            if k<=0:raise ValueError
            mom=(exp(-(k*lo-alp*lo*hi))*(1+k*lo)-exp(-(k*hi-alp*lo*hi))*(1+k*hi))/k**2
            fs=f+g*f*f+4*g*g*f**3/3+2*g**3*f**4
            low+=mom*max(ratio1,ratio2)*(-expm1(-so*fs))/so
        return low/up-cost,up
    base,up=lw(l,h)
    if h<=.43 and base<.0002:
        g=max(0,l-1/(2*H)-(1-a)*sqrt(300/y0)*h*h) if y0>0 else 0
        raw=smallkernel(a,.96,y0,y1,cap=h,g=g)[0]
        if raw>0:base=max(base,raw*d*d/(4*up))
    if base>.00015 or l<.72 or not others:return base,0
    rest=sqrt(1-l*l)
    smallpiece=smallkernel(a,1,y0,y1)[0]*d*d/4
    mid=min(lw(.25+(rest-.25)*j/8,.25+(rest-.25)*(j+1)/8,110)[0] for j in range(8)) if rest>.25 else 10
    glob=min(smallpiece,.55*mid)
    gR=max(0,sqrt(250*y0)/2-h-(1-l*l)/l)
    if gR>=so:return (20,)
    rr=gR/min(2*h/a,so-gR)
    return base+max(glob-.00015,0)*rr/up,glob

