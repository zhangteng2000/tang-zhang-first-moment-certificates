#!/usr/bin/env python3
"""Pure rational check for the convex-entropy, three-time-interval theorem.
All parameter ranges are handled analytically; there is no sampling.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def main():
 checks={}
 def pos(n,v):
  assert v>0,(n,v)
  checks[n]=str(v)
 def tay(x,m):
  term=F(1);ss=term
  for j in range(1,m+1):term*=x/j;ss+=term
  return ss
 pos('exp_5_over_2_above_12',tay(F(5,2),6)-12)
 pos('exp_3_above_20',tay(F(3),8)-20)
 pos('e_below_11_over_4',F(11,4)-F(65,24)-F(1,100))
 pos('log_500_above_6',500-F(11,4)**6)
 assert 400*F(5,4)==500
 pos('radial_cut_at_20',20*F(4,3)-F(73,3))
 pos('radial_cut_derivative',F(1,6)-F(7,146))
 pos('second_moment_below_221_over_100',F(221,100)-1-F(49,36)*F(441,500))
 T=F(125);d=F(429,1000);lam=F(4,5)*d
 rows=[]
 for name,E,Y,ceilings,total in [
  ('medium',F(5,2),F(111,100),[F(1,6),F(19,125),F(9,500),F(33,50)],F(299,300)),
  ('high_lower_endpoint',F(5),F(221,100),[F(1,72),F(31,100),F(7,200),F(7,50)],F(449,900))]:
  epow=12 if name=='medium' else 144
  early=2*Y/(T*lam**2)
  middle=F(3,5)*Y*T/4800
  late=2*T*Y/((lam*T-3*E)*epow)
  pos(name+'_early',ceilings[1]-early)
  pos(name+'_middle',ceilings[2]-middle)
  pos(name+'_late',ceilings[3]-late)
  pos(name+'_middle_exp_lower',F(4,25)*d*T-F(17,2))
  pos(name+'_late_positive_denominator',lam*T-3*E)
  assert sum(ceilings)==total
  pos(name+'_total_below_one',1-total)
  rows.append({'case':name,'endpoint_entropy':str(E),'s_upper':str(Y),
   'early_rational_bound':str(early),'middle_rational_bound':str(middle),
   'late_rational_bound':str(late),'table_ceilings':list(map(str,ceilings)),
   'total_upper':str(total)})
 Y=F(221,100);alpha=F(1193,6250)
 early=2*Y/(T*(F(4,5)*F(289,1000))**2)
 late=2*Y/(alpha*32000)
 pos('high_upper_early',F(2,3)-early)
 pos('high_upper_middle_f_min',F(1193,31250)-F(1,125))
 pos('high_upper_middle_f_right_concavity',F(1082,1000)-F(1008,1000)*F(4,5))
 pos('high_upper_middle_linear_intercept',F(2801,450)-6)
 pos('high_upper_middle_linear_slope',F(6098,2025)-3)
 pos('high_upper_middle_bound',F(1,4)-F(221,900))
 pos('exp_5_over_3_above_4',1+F(5,3)+F(5,3)**2/2-4)
 pos('high_upper_late',F(1,1000)-late)
 pos('high_upper_endpoint',F(1,1000)-F(2,8000))
 pos('high_upper_ud_increasing',F(373,1000)-F(336,1000))
 total=F(1,1000)+F(2,3)+F(1,4)+F(1,1000)
 assert total==F(689,750)
 pos('high_upper_total_below_one',1-total)
 rows.append({'case':'high_upper_endpoint','endpoint_entropy':'E0>20','s_upper':'221/100',
  'early_rational_bound':str(early),'middle_rational_bound':'221/900',
  'late_rational_bound':str(late),'table_ceilings':['1/1000','2/3','1/4','1/1000'],
  'total_upper':str(total)})
 result={'status':'PASS','N_min':500,'a_min':'1/2','entropy_max':'(16/5)log N+1',
  'time_breaks':['0','1/5','4/5','1'],
  'method':'Convexity in E with a fixed second-moment upper bound, plus three elementary time intervals. All exponentials reduced to e^(5/2)>12 and e^3>20. No interval exp evaluator or sampling.',
  'rows':rows,'exact_comparison_count':len(checks),'comparisons':checks,
  'scope':'Identical to uniform_large_product_500.tex; supersedes its four-time-interval proof.'}
 Path(__file__).with_name('large_product_convex_500_result.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
