#!/usr/bin/env python3
"""Exact scalar checks for convex entropy endpoint exclusion.
No sampling is used for any interval comparison.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

def main():
    margins={}
    def positive(name,z):
        assert z>0,(name,z)
        margins[name]=str(z)
    kap=F(259,25)
    log2lo=2*sum((F(1,(2*j+1)*3**(2*j+1)) for j in range(4)),F(0))
    positive('inverse_radius_kappa',kap*(log2lo-F(1,2))-2)
    # Entropy controls for E<=5/2, and improved controls for E<=5.
    positive('phi_11_over_2_above_5_over_2',F(81,32)-F(5,2))
    positive('exp_7_over_3_above_17_over_2',sum((F(7,3)**j/F(factorial(j)) for j in range(5)),F(0))-F(17,2))
    positive('phi_17_over_2_above_5',F(31,6)-5)
    positive('sigma_17_over_2_below_11',11-F(675,62))
    # sqrt(b+c v+K*kappa*v²) convexity, b in [1/2,1].
    # First discriminant is increasing in b for K>=8; second is concave.
    for K in [F(8),F(11)]:
        positive(f'convex_branch1_K{K}_min',2*kap*K-(1+kap)**2)
        positive(f'convex_branch1_K{K}_derivative_min',4*kap*K-4*(2+kap))
        for b in [F(1,2),F(1)]:
            positive(f'convex_branch2_K{K}_b{b}',4*b*kap*K-(K*b+6)**2)
    # c=K/N<=1/10 gives convexity of exp(-E)sqrt(1+cE).
    positive('exp_sqrt_second_derivative',1-F(1,10)-F(1,400))
    positive('Cauchy_coefficient',F(177,200)**2-F(25,32))
    # E=0, T>=120. theta>=1/4+u/32 and the sum increases with u.
    positive('zero_entropy_derivative',F(177,400)-F(900,29**3))
    positive('zero_entropy_lower_case_margin',1-F(177,200)-F(1920,17161)-F(1,10000))
    # E=5/2, T=120. theta=5/48+u/75.
    A=F(5,48);B=F(1,75)
    q2=F(341,7200)
    positive('E2p5_branch2_u2',A*A-2*B+q2)
    # For first branch, all higher terms positive; constant + linear min suffices.
    c0=F(97,400)-2*A
    c1=A*A-2*B-F(109,7200)
    positive('E2p5_branch1_constant',c0)
    assert c1<0
    positive('E2p5_branch1_constant_plus_linear',c0+c1)
    positive('E2p5_error_decreasing',2*F(8,5)*120-20*F(23,2))
    positive('exp_5_over_2_above_12',sum((F(5,2)**j/F(factorial(j)) for j in range(7)),F(0))-12)
    positive('E2p5_primitive_coefficient',F(2,25)**2-F(1,144)*F(175,192))
    positive('E2p5_lower_margin',1-F(480,529)-F(2,25)-F(1,10000))
    # E=5, T=236. K=11, c2 is the larger branch for all b>=1/2.
    positive('E5_larger_branch',F(9,2)+6-kap)
    A=F(33,472);B=F(1,40)
    q2=F(55,472)-F(2849,55696)
    positive('E5_theta_u2',A*A-2*B+q2)
    positive('E5_error_decreasing',2*F(59,10)*236-55*F(31,2))
    positive('E5_moment_below_concentration',F(32,25)-F(291,236))
    positive('E5_lower_margin',1-F(944,961)-F(1,100)-F(1,10000))
    # Upper-centroid bounds, integration endpoint a/2.
    positive('upper_zero_low',1-F(531,800)-F(480,2401)-F(1,100))
    positive('upper_terminal_low',1-F(1,16)-F(896000,2187441)-F(1,100))
    positive('upper_zero_high',1-F(531,800)-F(944,10201)-F(1,100))
    positive('upper_terminal_high',1-F(3,400)-F(291,529)-F(1,100))
    # Elementary exponential comparisons used in the proof.
    positive('exp_one_above_8_over_3',sum((F(1,factorial(j)) for j in range(5)),F(0))-F(8,3))
    positive('exp_10_above_10000',F(8,3)**10-10000)
    positive('exp_5_above_100',F(8,3)**5-100)
    # e^(3/8)<1/(1-3/8)=8/5 is insufficient; quadratic-tail estimate.
    # e^x <= 1+x + x²/[2(1-x/3)] for 0<=x<3 (k!>=2*3^(k-2), k>=2).
    x=F(3,8)
    positive('exp_3_over_8_below_3_over_2',F(3,2)-(1+x+x*x/(2*(1-x/3))))
    result={'status':'PASS','statements':[{'T_min':120,'entropy_max':'5/2'},{'T_min':236,'entropy_max':'5'}],
      'scope':'All simple interior marked-zero configurations at exact first reciprocal moment; no additional radius or centroid-sign assumption.',
      'mechanism':'Convexity in total radial entropy reduces both centroid cases to the two entropy endpoints; no entropy bootstrap.',
      'rational_comparisons':len(margins),'margins':margins}
    Path(__file__).with_name('entropy_endpoint_result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
