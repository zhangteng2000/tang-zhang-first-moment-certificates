#!/usr/bin/env python3
"""Exact scalar audit: E<=5/2 and Na^2>=125 are impossible.

Every polynomial comparison is valid on the complete real interval [0,1].
Degree and t extensions use the monotonicity arguments written in the proof.
This program also checks all scalar constants in the 32/25 concentration lemma.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import hashlib
import json

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]


def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):out[i+j]+=x*y
    return out


def difference(theta,product):
    out=mul([1,-theta[0],-theta[1]],[1,-theta[0],-theta[1]])
    for i,x in enumerate(product):out[i]-=x
    return out


def main():
    margins={};polynomials={}
    def pos(key,value):
        assert value>0,(key,value)
        margins[key]=str(value)
    alpha=F(7,25)
    pos('concentration_sqrt',F(53,100)**2-alpha)
    pos('concentration_inverse_sqrt',F(19,10)**2*alpha-1)
    pos('concentration_segment_base',F(15,16)-alpha*(2+F(106,100)+alpha))
    pos('concentration_segment',F(3,25)-F(1520,263)*F(15,16)**61)
    for k,bound in [(4,F(1,1000)),(5,F(1,5000))]:
        c2=F(120**120,k**k*(120-k)**(120-k)*comb(120,k)**2)
        pos('concentration_cauchy_'+str(k),bound**2-c2)
    pos('concentration_order2',F(1,100)-F(1,119))
    pos('concentration_order3',F(1,1000)**2-F(4)*alpha/F(118**2*119))
    error=F(1,100)+F(1,1000)+F(7,25000)+F(371,12500000)+F(196,1175)
    pos('concentration_coefficient_sum',F(9,50)-error)
    assert F(3,10)+F(3,10)**2*alpha==F(813,2500)
    pos('concentration_log',F(2,5)-F(813,2500))
    pos('concentration_variance_entropy',120*(1-F(53,100))**2-1)
    pos('concentration_S',F(8,7)**2-(1+alpha))
    pos('concentration_radial_entropy',F(175,424)-F(2,5))

    log2lo=2*sum(F(1,3**(2*j+1)*(2*j+1)) for j in range(4))
    pos('inverse_entropy_constant',F(259,25)*(log2lo-F(1,2))-2)
    pos('radius_5_5',F(81,32)-F(5,2))
    pos('radius_4',F(3,2)-F(5,4))
    pos('radius_3_5',F(75,64)-1)
    pos('radius_2',F(3,10)-F(9,40))
    pos('P_implies_E1',F(8,3)-F(5,2))
    pos('exp10',F(8,3)**10-10000)
    pos('exp_5_over_4',1+F(5,4)+F(5,4)**2/2+F(5,4)**3/6-F(10,3))
    pos('log_5_over_4',F(9,40)-(F(1,4)-F(1,4)**2/2+F(1,4)**3/3))

    # P<=2/5, E<=5/4: whole-u affine theta bound.
    product=[F(1),-F(941,2500),-F(473,125000)]
    dif=difference((F(3,16),F(0)),product)
    assert dif[0]==0 and all(x>=0 for x in dif) and dif[1]>0
    polynomials['low_E_theta']=[str(x) for x in dif]
    pos('low_E_IBP',1-F(2,5)-F(33920,128881)-F(1,10000))
    # Higher E: one affine theta bounds both terms of the maximum on [0,1].
    first=[1,-F(11,50),-F(732,15625)]
    dif=difference((F(11,100),F(9,500)),first)
    assert dif[:2]==[0,0] and all(x>0 for x in dif[2:])
    polynomials['high_E_first_theta']=[str(x) for x in dif]
    second=[1,-F(158,625),F(411,31250)]
    dif=difference((F(11,100),F(9,500)),second)
    assert dif[0]==0
    c,l,z,w=dif[1:]
    assert z>0 and w>0
    pos('high_E_second_theta_decreasing',-(l+2*z+3*w))
    pos('high_E_second_theta',c+l+z+w)
    assert c+l+z+w==F(1,31250)
    polynomials['high_E_second_theta']=[str(x) for x in dif]
    # -f'(u)=(615/2+45u)/(51/4+9u/4)^3 decreases on [0,1].
    assert 45*F(51,4)-3*F(9,4)*F(615,2)<0
    pos('high_E_error_derivative',F(3,20)-F(615,2)/F(51,4)**3)
    assert F(3,10)+F(29,45)==F(17,18)
    pos('high_E_unified_IBP',1-F(17,18)-F(1,10000))

    for index,K,E,theta,target in [
        (1,F(16,3),F(1),(F(9,50),F(7,200)),F(4,5)),
        (2,F(3,4),F(9,40),(F(11,50),F(23,400)),F(8,9)),
    ]:
        product=mul([1,K/125],[1,-F(1,2)+F(259,25)*E/125])
        dif=difference(theta,product)
        assert dif[0]==0
        c,l,z,w=dif[1:]
        if index==1:
            assert c>0 and z>0 and w>0
            pos('bootstrap1_negative_discriminant',4*c*z-l*l)
        else:
            assert z>0 and w>0
            pos('bootstrap2_decreasing',-(l+2*z+3*w))
            pos('bootstrap2_theta',c+l+z+w)
            assert c+l+z+w==F(123181,500000000)
        polynomials['bootstrap'+str(index)]=[str(x) for x in dif]
        A=125*theta[0]-1;B=125*theta[1]
        assert 2*B*125-K*A>0
        derivative_upper=(2*B*125-K*A+K*B)/A**3
        pos(f'bootstrap{index}_derivative',F(1,8)-derivative_upper)
        endpoint=(125+K)/(A+B)**2
        pos(f'bootstrap{index}_IBP',1-target-endpoint-F(1,10000))
        assert 125*theta[0]>10
    pos('final_centroid_concentration_gap',F(32,25)*F(8,9)**2-F(503,500))

    # Positive centroid: exact completion of the square and all three errors.
    assert F(761,64)-4*F(11,16)**2==10
    assert 8*F(11,16)==F(11,2)
    assert 125/F(5)-F(761,64)==F(839,64)
    pos('positive_endpoint_exponent',F(3,5)*F(839,64)-7)
    pos('positive_exp7',2**7-100)
    pos('positive_primitive_exponent',F(125,50)-F(3,10)-2)
    pos('positive_exp2',1+2+F(2**2,2)+F(2**3,6)-6)
    integral=145/F(839,64)**2
    assert integral==F(593920,703921)
    pos('positive_centroid_total',1-F(1,100)-F(1,10)-integral)

    # Extension for a>=1/2, t>=250 and E<=5.
    pos('extension_radius',F(96,19)-5)
    pos('extension_P',sum(F(5,2)**j/F([1,1,2,6,24][j]) for j in range(5))-10)
    dif=difference((F(63,1000),F(1,25)),[1,-F(19,150),-F(1159,15625)])
    assert dif[0]==0
    c,l,z,w=dif[1:]
    assert c>0 and z>0 and w>0
    pos('extension_theta_discriminant',4*c*z-l*l)
    polynomials['extension_theta']=[str(x) for x in dif]
    assert F(190,3)*F(59,4)-20*250<0
    pos('extension_negative_centroid',1-F(1,10)-F(12760,14283)-F(1,10000))
    assert F(250,4)-F(122,3)==F(131,6)
    pos('extension_endpoint_exponent',F(131,12)-10)
    pos('extension_exp_3_over_8',F(2,5)-F(3,8))
    pos('extension_positive_centroid',1-F(3,40)-F(11280,17161)-F(1,10000))

    specs=[
      ('compact-large.html',1000,None,F(1,2),F(499,500),
       'The whole E<5 branch, both centroid signs, via the extension. The original 5<=E<=E0 estimates remain.'),
      ('boundary-large.html',1000,None,F(499,500),F(1),
       'The whole E<=5 subrange via the extension. The original 5<E<=E0 estimates remain until their product lower bound is obtained.'),
      ('boundary-500.html',500,1000,F(1,2),F(1),
       'The complete original E<=5/2 branch, both centroid signs, on the full outer radius interval.'),
      ('boundary-300.html',300,500,F(37,40),F(1),
       'The complete original E<=5/2 branch, both centroid signs.'),
      ('boundary-250.html',250,300,F(24,25),F(1),
       'The complete original E<=5/2 branch, both centroid signs.'),
      ('boundary-seam.html',250,300,F(37,40),F(24,25),
       'The complete original E<=5/2 joining-strip branch, both centroid signs.'),
      ('grid-entropy.html',200,250,F(9,10),F(1),
       'The complete original E<=5/2 branch, including its initial product estimates and both centroid signs.'),
      ('grid-boundary.html',150,200,F(47,50),F(1),
       'The complete original E<=5/2 branch, both centroid signs; no five-strip/four-step entropy iteration remains.'),
    ]
    mapping=[]
    for file,nlo,nhi,alo,ahi,scope in specs:
        mint=nlo*alo**2
        assert mint>=125
        path=ROOT/'arguments'/file
        extension=file in ('compact-large.html','boundary-large.html')
        if extension:assert mint>=250 and alo>=F(1,2)
        mapping.append({'source':str(path.relative_to(ROOT)),
          'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
          'N':[nlo,nhi],'a':[str(alo),str(ahi)],'E_max':'5' if extension else '5/2',
          'minimum_Na2':str(mint),'threshold_margin':str(mint-(250 if extension else 125)),
          'scope':scope,'retained':'All higher-entropy, angular, drift, dominant-radius, middle-annulus, and small-radius arguments outside the stated replacement remain.'})
    report={'status':'PASS',
      'statement':'No exact-first-moment configuration with an interior simple marked zero can satisfy Na^2>=125 and -log(P)<=5/2.',
      'centroid_hypothesis':None,'MEC_hypothesis':False,
      'concentration_used':{'n_min':121,'factor':'32/25'},
      'extension':{'a_min':'1/2','Na2_min':250,'E_max':5},
      'domain':'All real 0<a<1 and every integer N with Na^2>=125; polynomial comparisons cover whole closed u intervals.',
      'source_mapping':mapping,'rational_margins':margins,'polynomials':polynomials,
      'original_arithmetic_replayed':False,
      'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      'distribution_note':'Portable distribution locator update only; scalar mathematics and source-domain comparisons are unchanged.'}
    (BASE.parent/'uniform_low_entropy_result.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('rational_margins','polynomials')},indent=2))


if __name__=='__main__':main()
