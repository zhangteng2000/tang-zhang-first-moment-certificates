from math import sqrt,exp,expm1
def Btag(z):
 z=min(1,max(0,z));w=sqrt(1-z*z);return (z+3*w)/(z+w)**3
def vals(l,h,g0,g1):
 N=500; H=sqrt(N/g1); a=max(.5,1-1/(l*H)); A=a*H
 ycrit=(2/l+8)**2/N
 if g0>ycrit:return (20,)
 if g1>ycrit:g1=ycrit;H=sqrt(N/g1);a=max(.5,1-1/(l*H));A=a*H
 d=max(.65,sqrt(1-g1),sqrt(max(0,1-8/A))); e=sqrt(1-g0)/a
 if d>e:return (20,)
 C=max(d*A,H*sqrt(1-g1)); X=max(d*H,C)
 p=(l-1/H)/sqrt(1-g0);q=min(1,h/sqrt(1-g1))
 if p>q or p>1:return (20,)
 r=min(1,sqrt(1-l*l)/sqrt(1-g1))
 up=max(Btag(p),Btag(q))
 so=4
 for dl,sc in [(.75,3.8),(.8,3.6),(.9,3.2),(.93,3.1),(1.,3.),(1.2,2.7)]:
  if d>=dl:so=sc
 if g0>(2/l+2*so)**2/N:return (20,)
 pts=[0,.1,.2,.35,.5,.75,1,1.25,1.5,2,2.5,3,4,5,6,7,8]
 low=0
 for lo,hi in zip(pts,pts[1:]):
  if hi>C:break
  ratio1=(1-h*h)*min((1+p*u)/(1+r*u) for u in [lo,hi])
  c=(1-hi/C)**2
  v=0 if g0*p==0 else sqrt((1-g0)*c*(1-p)/(g0*p))-1
  v=min(hi,max(lo,v));ratio2=(1+p*v)*(g0+(1-g0)*c/(1+v))-h*h
  f=min(u*(1-u/C)/(1+q*u)**2 for u in [lo,hi])/e
  alp=(1-p*p)/(2*(1-hi/(1+a)/X)); k=q+alp*(lo+hi)
  mom=(exp(-(k*lo-alp*lo*hi))*(1+k*lo)-exp(-(k*hi-alp*lo*hi))*(1+k*hi))/k**2
  low+=mom*max(ratio1,ratio2)*(-expm1(-so*f))/so
 cost=2/A
 return low/up-cost,low/up,cost,a,H,d,so
