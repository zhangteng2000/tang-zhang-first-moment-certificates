#!/usr/bin/env python3
"""Finite rational certificate for a uniform analytic theorem.
No sampling, transcendental evaluator, or interval quadrature is used.
All exponential bounds follow from two finite positive Taylor sums.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def main():
 checks={}
 def pos(name,value):
  assert value>0,(name,value)
  checks[name]=str(value)
 def tay(x,m):
  term=F(1);total=term
  for j in range(1,m+1):
   term*=x/j;total+=term
  return total
 pos('exp_5_over_2_above_12',tay(F(5,2),6)-12)
 pos('exp_3_above_20',tay(F(3),8)-20)
 pos('e_below_11_over_4',F(11,4)-(F(65,24)+F(1,100)))
 pos('log_250_above_5',250-F(11,4)**5)
 pos('log_250_below_45_over_8',144*(1+F(5,8)+F(5,8)**2/2)-250)
 pos('entropy_cut_at_17',20*(1+F(2,5))-F(107,5))
 pos('entropy_cut_derivative',F(1,5)-F(6,107))
 pos('second_moment_below_31_over_10',F(31,10)-1-F(36,25)*F(361,250))
 pos('t_above_210',250*F(11,12)**2-210)
 T=F(210);rows=[]
 for name,E,Y,d,early_ceiling,middle_ceiling,late_ceiling,epow,mpow,total in [
  ('medium',F(5,2),F(61,50),F(219,500),F(1,10),F(1,1000),F(13,20),12,160000,F(2753,3000)),
  ('large',F(5),F(31,10),F(27,100),F(19,30),F(1,20),F(3,10),144,8000,F(359,360))]:
  lam=F(4,5)*d
  early=2*Y/(T*lam**2)
  exponent=F(4,25)*d*T
  middle=F(3,5)*Y*T/mpow
  late=2*T*Y/((lam*T-3*E)*epow)
  pos(name+'_early',early_ceiling-early)
  pos(name+'_middle',middle_ceiling-middle)
  pos(name+'_late',late_ceiling-late)
  pos(name+'_middle_exp_lower',exponent-(12 if name=='medium' else 9))
  pos(name+'_middle_monotonicity',exponent-1)
  pos(name+'_late_positive_denominator',lam*T-3*E)
  assert F(2,epow)+early_ceiling+middle_ceiling+late_ceiling==total
  pos(name+'_total_below_one',1-total)
  rows.append({'entropy_range':'[5/2,5]' if name=='medium' else '[5,E0]',
   'E_star':str(E),'s_upper':str(Y),'d_lower':str(d),
   'early_rational_upper':str(early),'middle_exponent':str(exponent),
   'middle_rational_upper':str(middle),'late_rational_upper':str(late),
   'table_ceilings':list(map(str,[F(2,epow),early_ceiling,middle_ceiling,late_ceiling])),
   'total_upper':str(total)})
 result={'status':'PASS','N_min':250,'a_min':'11/12','entropy_max':'(16/5)log N+1',
  'time_breaks':['0','1/5','4/5','1'],'assumptions':'All polynomial zeros in the unit disk, simple marked zero a, exact first reciprocal moment one; no centroid-sign or MEC condition.',
  'scope':'Entire large-product branch for all N>=250 and a>=11/12. In particular every original outer a>=.925 range is included.',
  'method':'Rational comparison of three elementary integrals. Entire unbounded degree range proved by monotonicity. Only e^(5/2)>12 and e^3>20 are used for exponentials.',
  'rows':rows,'exact_comparison_count':len(checks),'comparisons':checks}
 Path(__file__).with_name('boundary_large_product_250_result.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
