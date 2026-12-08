from pathlib import Path
import sys
w=Path(__file__).resolve().parent
sys.path.insert(0,str(w))
from audit import I,exp,log,sqrt,mx
for lo,hi in [('.94','.945'),('.945','.95'),('.95','.96'),('.96','.975'),('.975','1')]:
 l=I(lo);a=I(hi);N=I(150);E=I('2.5');b0=1-l*l/2
 stats=[]
 for i in range(4):
  K=I('7.25') if i==0 else I('5') if i==1 else I('3.26')
  if i==1:assert E<I(1)
  if i>=2:assert E<1-log(I(2))
  tau=I('10.36');H=1+K*E/N
  B=sqrt(b0+(mx(2*b0+tau,K*b0+6)+K*tau*E/N)*E/N)
  P=1-H*a*a*N/((1-B)*N-1)**2-exp(-(1-B)*N);E=-log(P)
  stats.append((float(B),float(P)))
 V=a*a*(1+1/N)/(1-B-2/N)**3*(2*N+I('3.26')/P)/N**2
 assert V<I('.998')
 assert 20*N*N*B**148<I('.001')
 print(lo,hi,stats,'center',float(V))
