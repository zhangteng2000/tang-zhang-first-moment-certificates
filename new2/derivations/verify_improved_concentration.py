#!/usr/bin/env python3
"""Exact scalar checks for n>=13 factor 6/5 and n>=35 factor 5/4."""
from fractions import Fraction as F
from math import comb
import json
from pathlib import Path


def c2(N,k):return F(N**N,k**k*(N-k)**(N-k)*comb(N,k)**2)


def main():
    margins={}
    def pos(name,value):
        assert value>0,(name,value)
        margins[name]=str(value)
    assert c2(12,4)==F(81,880)**2
    pos('N12_c5',F(3,40)**2-c2(12,5))
    pos('N12_order3',F(27,1000)**2-F(4,5*10**2*11))
    pos('sqrt_one_fifth',F(9,20)**2-F(1,5))
    pos('N12_integrated_segment',F(9,50)-F(125,11)*F(69,125)**7)
    T12=F(1,11)+F(27,1000)+F(81,4400)+F(27,4000)+F(4,55)+F(9,50)
    assert T12==F(3483,8800)
    pos('N12_relative_error',F(2,5)-T12)
    assert F(2,5)+F(2,5)**2*F(1,5)==F(54,125)
    pos('N12_variance_entropy',12*(1-F(9,20))**2-1)
    pos('N12_S_bound',F(11,10)**2-F(6,5))
    pos('N12_radial_entropy',F(10,23)-F(54,125))
    pos('N34_order2',F(1,30)-F(1,33))
    pos('N34_order3',F(1,160)**2-F(1,32**2*33))
    pos('N34_c4',F(3,250)**2-c2(34,4))
    pos('N34_c5',F(1,200)**2-c2(34,5))
    pos('N34_integrated_segment',F(7,40)-F(64,9)*F(13,16)**18)
    T34=F(1,30)+F(1,160)+F(3,1000)+F(1,1600)+F(1,8)+F(7,40)
    pos('N34_relative_error',F(7,20)-T34)
    assert F(7,20)+F(7,20)**2*F(1,4)==F(609,1600)
    pos('N34_log_error',F(2,5)-F(609,1600))
    pos('N34_variance_entropy',34*F(1,2)**2-1)
    pos('N34_S_bound',F(9,8)**2-F(5,4))
    pos('N34_radial_entropy',F(8,19)-F(2,5))
    result={'status':'PASS','statements':[{'n_min':13,'factor':'6/5'},{'n_min':35,'factor':'5/4'}],
      'scope':'All polynomial degrees above the stated thresholds; simple interior mark; E|q|<=1.',
      'method':'The same centroid proof, with exact integration of a linear majorant on its short terminal segment.',
      'rational_margins':margins}
    output=Path(__file__).with_name('improved_concentration_result.json')
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
