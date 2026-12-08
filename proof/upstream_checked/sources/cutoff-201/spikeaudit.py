from pathlib import Path
import sys
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p))
from audit import I, sqrt,mn,mx
def run(w):
 W=I(w);m=sqrt(1-W);H=sqrt(199/(4*W));a=1-1/(m*H)
 for _ in range(6):
  k=m-I('2.5')/H
  U=(1+(3/k**2+2*sqrt(W)/k**3+6*W/k**4)*W)/(1-W/k**2)+I('.0001')
  for _ in range(5):
   den=1-(1/k**2+2*U/k**3)*W
   assert den>I(0)
   kap=(2*U**2/k**3+I('.0001'))/den
   U=mn(U,1+kap*W+I('.0001'))
  kap=(2*U**2/k**3+I('.0001'))/(1-(1/k**2+2*U/k**3)*W)
  H=mx(H,I(199)/2/(U+W/(a*m)));a=mx(a,1-1/(m*H))
 # Safe to recompute k using the final improved H. U and kap were bounded by
 # the prior round, hence still apply independently with that stronger H.
 k=m-I('2.5')/H;c=m-2/H;hi=c-4/H
 e=(1/k**2+2*U/k**3)*W
 P1=1/k**2/hi**2+2/k**3/hi
 P2=(2*P1+6/k**4)/hi
 err=2/c*(1/(1-4/(c*H))**3-1+e)/(1-e)+P2*W*U**2/(1-e)+I('1e-9')
 M=2*sqrt(U**2-c**2)/c**2
 yc=8/a**2
 eta=(M**2)/(H/yc-4/c)*I('1.013')
 assert 1-yc/H*(4/c+M**2/eta)>0
 K=mn(2*c/U**2-err-eta,(I('.75')-sqrt(W/(1-W)))/sqrt(W)-kap)-I('1e-8')
 return H,a,U,kap,err,K,c
ww=['.025','.0221','.0163','.0110','.0086','.0079','.0077']
for j,w in enumerate(ww):
 H,a,U,kap,err,K,c=run(w);v=1/K
 print(w,*[round(float(x),7) for x in [H,U,kap,err,K,v/H]])
 if j+1<len(ww):assert v/H<I(ww[j+1])
dt=1/c;t0=I(199)/2-(1+a)/(2*a)*dt*v
R=t0-kap*v;ell=1/(1+a);X=I(200)-R-I(199)/2
Q=X*(X+2*ell);adv=(1+a)/(2*a)*dt*Q/H
B=(Q+2*ell*adv+ell*adv)/t0
gain=1-2*B-v*err-I('1e-8')
# Reserve function (1+a/2)/[(1+a)^2(1−a/2)] >= (1+a_min/2)/(4(1-a_min/2)).
need=2*ell-(1+a/2)/(4*(1-a/2))
assert X+ell<4
assert gain>need+I('.02')
print('max rest',float(X+ell),'gain',float(gain),'needed upper',float(need))
