#!/usr/bin/env python3
"""Nine entropy endpoints for every inner-bridge degree N>=1400.
All arithmetic is rational. Taylor intervals enclose exponentials; each
of thirty fixed time panels bounds the whole unbounded z=Na^2 range.
No sampling of N, a, entropy, or polynomial configurations is performed.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json

BITS=160
SCALE=2**BITS

def low(x):return F(x.numerator*SCALE//x.denominator,SCALE)
def high(x):return -low(-x)
class I:
 def __init__(self,l,h=None):self.l=F(l);self.h=F(l if h is None else h);assert self.l<=self.h
 def __add__(self,o):
  o=asI(o);return I(low(self.l+o.l),high(self.h+o.h))
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,o):return self+-asI(o)
 def __rsub__(self,o):return asI(o)+-self
 def __mul__(self,o):
  o=asI(o);vals=[self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h];return I(low(min(vals)),high(max(vals)))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=asI(o);assert o.l>0 or o.h<0
  return self*I(low(1/o.h),high(1/o.l))
 def __rtruediv__(self,o):return asI(o)/self

def asI(x):return x if isinstance(x,I) else I(x)
@lru_cache(None)
def ex(x):
 x=F(x)
 if x<0:return 1/ex(-x)
 term=F(1);ss=term;M=80
 for j in range(1,M+1):term*=x/j;ss+=term
 nxt=term*x/(M+1);ratio=x/(M+2);assert ratio<1
 tail=nxt/(1-ratio)
 return I(low(ss),high(ss+tail))

def main():
 checks={};rows=[]
 def pos(n,v):assert v>0,(n,v);checks[n]=str(v)
 def tay(x,m):
  t=F(1);ss=t
  for j in range(1,m+1):t*=x/j;ss+=t
  return ss
 assert F(8,3)+F(1,24)/(1-F(1,5))==F(87,32)
 pos('sqrt_e_below_33_over_20',F(33,20)**2-F(87,32))
 pos('cutoff_log20_below3',tay(F(3),8)-20)
 pos('cutoff_log10000_below_461_over_50',ex(F(461,50)).l-10000)
 pos('log2_below_7_over_10',tay(F(7,10),3)-2)
 pos('reflected_tail_ratio_5_over_2',tay(F(5),12)-F(289,2))
 pos('radius6_entropy_above3',tay(F(2),3)-6)
 pos('radius9_entropy_above_53_over_10',tay(F(5,2),6)-9)
 pos('radius14_entropy_above_461_over_50',tay(F(3),8)-14)
 pos('reflection_floor7',1121-F(87,32)**7)
 pos('reflection_floor_13_over_2',701-F(87,32)**6*F(33,20))
 p=F(1,20);last=F(19,20);kp=(1-p)/(1+p)**2
 panels=[F(5+3*j,100) for j in range(31)]
 ranges=[('inner',F(1,10),F(1,5),F(3),6,F(7),[F(676,1000),F(895,1000),F(927,1000)]),
  ('middle',F(1,5),F(19,40),F(53,10),9,F(13,2),[F(889,1000),F(687,1000),F(979,1000)]),
  ('outer',F(19,40),F(1,2),F(461,50),14,F(13,2),[F(643,1000),F(189,1000),F(185,1000)])]
 for name,a0,a1,eps,R,L,ceilings in ranges:
  z0=1400*a0*a0;Y=1+F((R-1)**2,1400);v=F(8,9)*L;delta=a1/(1+a1);g=1+2*a1
  nodes=[F(0),F(2,5)*L,eps];assert nodes[1]<eps
  for index,(E,ceiling) in enumerate(zip(nodes,ceilings)):
   beta=F(1,2)-E/210
   eta=(L-g-F(5,2)*E) if E<=F(2,5)*L else (-F(5,3)*E-g+F(2,3)*L)
   theta=beta+min(F(0),eta)/z0
   pos(name+str(index)+'_decay',theta)
   early=Y*p/(theta*kp)*ex(delta*p-1)
   late=4*Y/(theta*last)*ex(delta-v*last*last)
   middle=I(0);panel_bounds=[]
   for left,right in zip(panels[:-1],panels[1:]):
    jj=lambda u:u*(1-u)/(1+u)**2
    m=min(jj(left),jj(right))
    zz=max(z0,1/(beta*m))
    val=Y*zz/(2*v)*ex(delta*right-(beta*zz+eta)*m)*(ex(-v*left*left)-ex(-v*right*right))
    assert val.l>0
    middle+=val
    panel_bounds.append(str(val.h))
   primitive=a1*ex(-E);endpoint=ex(-v)
   total=primitive+endpoint+early+middle+late
   assert total.h<ceiling,(name,E,float(total.h),float(ceiling))
   pos(name+str(index)+'_ceiling_below1',1-ceiling)
   rows.append({'radius_range':[str(a0),str(a1)],'entropy_max':str(eps),'entropy_node':str(E),
    'z_lower':str(z0),'s_upper':str(Y),'reflection_floor':str(L),'beta':str(beta),'eta':str(eta),
    'primitive_upper_for_reading':float(primitive.h),'endpoint_upper_for_reading':float(endpoint.h),
    'early_upper_for_reading':float(early.h),'middle_upper_for_reading':float(middle.h),'late_upper_for_reading':float(late.h),
    'total_outward_upper_for_reading':float(total.h),'total_rational_ceiling':str(ceiling),
    'total_outward_rational_upper':str(total.h),'middle_panel_rational_upper_bounds':panel_bounds})
 result={'status':'PASS','N_min':1400,'fixed_time_panels':30,'time_panel_endpoints':list(map(str,panels)),
 'entropy_nodes_per_radius_row':3,'method':'Piecewise convexity in entropy, followed by a uniform analytic maximization over z>=1400*a_lower^2; thirty fixed one-dimensional time panels. Exact dyadic outward interval arithmetic with rational Taylor exponential bounds.',
 'no_sampling':'No finite sampling of N, a, z, E, or polynomial roots; every panel and z maximization is an analytic upper bound.',
 'rows':rows,'exact_comparison_count':len(checks),'comparisons':checks,
 'scope':'All original high-product branches of B: N>=1400, a in [.1,.5], with original product cutoffs .05/.01/.005/.0001 as applicable. Small-product bridge rows remain.'}
 Path(__file__).with_name('inner_bridge_high_product_result.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
 for r in rows:print(r['radius_range'],r['entropy_node'],r['total_outward_upper_for_reading'],'<',r['total_rational_ceiling'])
if __name__=='__main__':main()
