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
  U=(1+(3/k**2+2*sqrt(w)/k**3+6*w/k**4)*w)/(1-w/k**2)+I('.0001')
  for j in range(5):
   e=1-(1/k**2+2*U/k**3)*w
   assert e>I(0)
   kappa=(2*U**2/k**3+I('.0001'))/e
   U=mn(U,1+kappa*w+I('.0001'))
  kappa=(2*U**2/k**3+I('.0001'))/(1-(1/k**2+2*U/k**3)*w)
  H=mx(H,(n0-1)/2/(U+w/(a*p)));a=mx(a,1-1/(p*H));ell=1/(1+a);sc=(1+a)/(2*a);delta=1/(p*H)
  v=w*Ht;X=mn(X,1+(sc/p+kappa)*v)
  H=mx(H,n0*(1-ell)+ell-X);C=X*(X+2*ell)
  v=mn(v,mx(((n-1)*ell**2+C)/(n*(1-ell)+ell-X) for n in [n0,n1]))
  w=mn(w,v/H);p=sqrt(1-w);k=p-I('2.5')/H;c=p-2/H;L=X+ell;ci=c-L/H;e=(1/k**2+2*U/k**3)*w
  T0=(n0-1)/I(2)-sc*delta*C
  assert ci>0 and e<I(1) and T0>0
  P1=1/(k*ci)**2+2/k**3/ci;P2=(2*P1+6/k**4)/ci
  eps=(2/c)*(1/(1-L/(c*H))**3-1+e)/(1-e)+P2*w*U**2/(1-e)+I('1e-7')
  Be=C*(1+3*ell*sc*delta)/T0;X2=2*Be+eps*v+delta*mx(0,sc*C-n0/I(2))+I('1e-7')
  X=mn(X,X2)
  if X<(1+a/2)/(4*(1-a/2)):return step+1,float(X),float((1+a/2)/(4*(1-a/2)))
 raise ValueError
for n in range(150,200,10):print(n,n+10,*proof(n,n+10))
