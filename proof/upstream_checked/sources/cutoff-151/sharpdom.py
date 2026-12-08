from pathlib import Path
import sys
w=Path(__file__).resolve().parent
sys.path.insert(0,str(w))
from audit import I,exp,sqrt,mn,mx
def proof(n0,n1):
 w=I('.025');p=sqrt(1-w);H=sqrt((n0-1)/(4*w));Ht=sqrt(n1+I(n1)**2/4);X=I(1e5)
 # All parameter cells retain the original eligibility δR<=1. Once initialized with a lower H, the integral recurrence for the dominant reciprocal gives U and kappa.
 for step in range(12):
  p=sqrt(1-w);a=mx(I('.94'),1-1/(p*H));ell=1/(1+a);sc=(1+a)/(2*a);delta=1/(p*H);k=p-I('2.5')/H
  D=exp(I('2.5')-p*H);wmin=I(n0-1)/(4*Ht**2)
  e0=(1+n1)*D
  U=(1+(3/k**2+2*sqrt(w)/k**3+6*w/k**4)*w+(1+n1+Ht**2)*D)/(1-w/k**2-e0)
  for j in range(5):
   den=1-(1/k**2+2*U/k**3)*w-e0
   assert den>I(0)
   kappa=U**2*(2/k**3+2*Ht*D/wmin)/den
   U=mn(U,1+kappa*w)
  kappa=U**2*(2/k**3+2*Ht*D/wmin)/(1-(1/k**2+2*U/k**3)*w-e0)
  H=mx(H,(n0-1)/2/(U+w/(a*p)));a=mx(a,1-1/(p*H));ell=1/(1+a);sc=(1+a)/(2*a);delta=1/(p*H)
  v=w*Ht;X=mn(X,1+(sc/p+kappa)*v)
  H=mx(H,n0*(1-ell)+ell-X);C=X*(X+2*ell)
  v=mn(v,mx(((n-1)*ell**2+C)/(n*(1-ell)+ell-X) for n in [n0,n1]))
  w=mn(w,v/H);p=sqrt(1-w);k=p-I('2.5')/H;c=p-2/H;L=X+ell;ci=c-L/H;e=(1/k**2+2*U/k**3)*w
  T0=(n0-1)/I(2)-sc*delta*C
  assert ci>0 and e<I(1) and T0>0
  P1=1/(k*ci)**2+2/k**3/ci;P2=(2*P1+6/k**4)/ci
  D=exp(I('2.5')-p*H); e0=(1+n1)*D;den=1-e-e0
  assert den>0
  H3error=D*(2/ci**3+2*Ht/ci**2+Ht**2/ci)
  eps=((2/c)*(1/(1-L/(c*H))**3-1+e+e0)+U**2*(P2*w+H3error))/den
  abs_error=2*D*U**2*Ht**2/den
  Be=C*(1+3*ell*sc*delta)/T0;X2=2*Be+eps*v+delta*mx(0,sc*C-n0/I(2))+abs_error
  X=mn(X,X2)
  if X<(1+a/2)/(4*(1-a/2)):return step+1,float(X),float((1+a/2)/(4*(1-a/2)))
 raise ValueError
if __name__=='__main__':
 low,high,step=tuple(map(int,sys.argv[1:4])) if len(sys.argv)>3 else (100,150,2)
 for n in range(low,high,step):print(n,min(n+step,high),*proof(n,min(n+step,high)))
