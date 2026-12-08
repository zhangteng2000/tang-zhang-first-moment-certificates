#!/usr/bin/env python3
"""Pure rational comparison of a uniform outer small-product drift lemma."""
from fractions import Fraction as F
from pathlib import Path
import json

def main():
 checks={}
 def pos(n,v):
  assert v>0,(n,v)
  checks[n]=str(v)
 def tay(x,m):
  t=F(1);ss=t
  for j in range(1,m+1):t*=x/j;ss+=t
  return ss
 pos('exp_5_over_2_above_12',tay(F(5,2),6)-12)
 pos('exp_3_above_20',tay(F(3),8)-20)
 assert F(8,3)+F(1,24)/(1-F(1,5))==F(87,32)
 pos('sqrt_e_below_33_over_20',F(33,20)**2-F(87,32))
 pos('e_below_11_over_4',F(11,4)-F(87,32))
 pos('exp3_below21',21-F(11,4)**3)
 bounds=[F(4,49)*(F(33,20)-F(9,2)/21),F(14,25)/20-F(24,25)/294,
  F(8,240)-14/F(11,4)**7,F(32,9)/240-F(26,9)/F(11,4)**7,
  F(66,25)/20-F(56,25)/294]
 ceilings=[F(59,500),F(1,40),F(11,500),F(13,1000),F(1,8)]
 for j,(b,c) in enumerate(zip(bounds,ceilings)):pos('gaussian_panel_'+str(j),c-b)
 assert sum(ceilings)==F(303,1000)
 pos('initial_sigma_above4',F(21,50)**2*250*F(11,12)**2-16)
 u=F(147,200);cc=u*u/(2-u)
 pos('initial_tail_N_monotone',F(16,5)*cc-1)
 pos('initial_tail_exp_above7',17*cc-7)
 pref=F(25*250,21)*(2-u)/34
 pos('initial_tail_below_1_over_50',F(1,50)-pref/800)
 pos('sigma12_tail_below_2_over_5',F(2,5)-F(1911,4800))
 pos('exp_6_over_5_above3',tay(F(6,5),3)-3)
 u=F(1953,3200);cc=u*u/(2-u);A=F(3200,93)
 pref=A*A*(2-u)/34
 pos('small_D_exp_above_9_over_2',17*cc-F(9,2))
 pos('exp_3_over_2_above_21_over_5',tay(F(3,2),4)-F(21,5))
 pos('small_D_tail_below_3_over_5',F(3,5)-pref/84)
 k=F(121,144)
 for label,z in [('lower',F(121,400)),('upper',F(625,1024))]:
  val=250*k*z*(1-z)**2/(4*(1-k*z))
  pos('product_drift_'+label,val-F(625,64))
 x=F(175,32)
 pos('exp5_above148',tay(F(5),12)-148)
 lowexp=148*tay(F(15,32),4)
 tail=F(400,121)*(x*x+3*x+3)/lowexp
 pos('large_D_tail_below_69_over_100',F(69,100)-tail)
 pos('P_negligible',F(1,4000)-F(2,20**5))
 pos('initial_contradiction',F(3999,4000)-F(303,1000)-F(1,50))
 pos('sigma12_contradiction',F(3999,4000)-F(2,9)-F(2,5))
 pos('small_D_contradiction',F(3999,4000)-F(903,1000))
 pos('large_D_contradiction',F(3999,4000)-F(993,1000))
 result={'status':'PASS','N_min':250,'a_min':'11/12','entropy_min':'(16/5)log N+1',
 'conclusion':'D>=2/5, sigma<4, D^2>1-8/A',
 'method':'Uniform Gaussian prefix on five fixed affine intervals, two global D ranges, rational endpoint comparisons; no numerical quadrature or degree sampling.',
 'gaussian_prefix_upper':'303/1000','large_D_tail_upper':'69/100','exact_comparison_count':len(checks),'comparisons':checks,
 'scope':'Only preliminary drift of original high-radius small-product branches; refined drift tables and angular/dominant-radius arguments remain.'}
 Path(__file__).with_name('outer_small_product_drift_result.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
