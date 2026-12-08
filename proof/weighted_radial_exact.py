"""Integer-only certificate from the angular part of the two-factor deletion identity."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path

Q=1<<56


def ceildiv(n,d):
    return -((-n)//d)


def down(v):
    v=Fraction(v)
    return v.numerator*Q//v.denominator


def up(v):
    v=Fraction(v)
    return ceildiv(v.numerator*Q,v.denominator)


def mul_down(a,b):
    return a*b//Q


def mul_up(a,b):
    return ceildiv(a*b,Q)


def divide_down(a,b):
    return a*Q//b


def divide_up(a,b):
    return ceildiv(a*Q,b)


def power_up(base,k):
    result=Q
    while k:
        if k&1:result=mul_up(result,base)
        k//=2
        if k:base=mul_up(base,base)
    return result


def sqrt_up(z):
    val=isqrt(z*Q)
    return val+(val*val<z*Q)


@lru_cache(maxsize=32768)
def radial_bound(box,panels=32):
    """All arithmetic after conversion of the input endpoints is integer arithmetic."""
    n,m,al,ah,yl,yh,xl,xh=box
    if (type(n) is not int or n!=m or n<2 or not 0<=al<=ah<=1 or
        not 0<yl<=yh or xl>xh or panels<=0 or Q%panels):
        raise ValueError('invalid angular-radial input')
    aa,ab=down(al),up(ah)
    y=max(Q,down(yl))
    # The disk gives r+a Re q>=1. At E r=1 this forces x>=0 for a>0.
    # At a=0 the marked root is central and the determinant gives s>1.
    if ah==0 or xh<0 or xl>1 or yh<1:
        return dict(closed=True,reason='disk or mean')
    x=max(0,down(xl))
    kappa=divide_up(ab,Q+ab)
    if y>Q+(n-1)*mul_up(kappa,kappa):
        return dict(closed=True,reason='second moment')
    rho=isqrt((n-1)*(y-Q)*Q)
    if rho>=(n-1)*Q:
        raise ArithmeticError('lower extreme modulus must be positive')
    variance=mul_down(rho,rho)//(n-1)
    a2=mul_up(ab,ab)
    left=Q-a2
    mod=min(Q,sqrt_up(max(0,Q-2*mul_down(aa,x)+a2)))
    endpoint=min(5*Q//4,mod+ab-mul_down(aa,aa))
    def product(t):
        rt_low=mul_down(rho,t)
        last=Q-rt_low//(n-1)
        return min(Q,mul_up(Q+mul_up(rho,t),power_up(last,n-1)))
    integral=0
    for j in range(panels):
        t=j*(Q//panels);u=t+Q//panels
        # A(t) <= 1-t(1-t)*Var/[(1+rho*t)(1-rho*t/(n-1))].
        tmin=min(mul_down(t,Q-t),mul_down(u,Q-u))
        denom=mul_up(Q+mul_up(rho,u),Q-mul_down(rho,t)//(n-1))
        angular_mass=Q-divide_down(mul_down(tmin,variance),denom)
        denom=Q-mul_up(mul_up(kappa,u),x)
        defect=divide_up(Q-x,denom)
        remaining=max(0,angular_mass-defect)
        spread=mul_up(angular_mass,angular_mass)-mul_down(remaining,remaining)
        area=ceildiv(u*u-t*t,2*Q)
        integral+=mul_up(area,mul_up(product(t),spread))
    right=mul_up(endpoint,product(Q))+n*mul_up(a2,integral)
    return dict(closed=right<left,reason='weighted angular integral',
                lower_left=left,upper_right=right,denominator=Q,panels=panels)

def verified_record(row):
    cfg=row.get('settings',{})
    if (cfg.get('algorithm')!='weighted-angular-rational-1' or cfg.get('target')!=[1,1] or
        row.get('certified') is not True or row.get('pending')!=[] or
        type(cfg.get('panels')) is not int or cfg['panels'] not in (16,32,64,128,256)):
        return False
    computed=radial_bound(tuple(row['root']),cfg['panels'])
    return computed['closed'] and computed==row.get('rational_certificate')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--panels',type=int,default=32,choices=(16,32,64,128,256))
    p.add_argument('--rules',action='store_true')
    op=p.parse_args();seen=set();rows=[];counts=Counter()
    files=sorted(op.input.glob('*.jsonl')) if op.input.is_dir() else [op.input]
    for f in files:
        for line in f.read_text(encoding='utf-8-sig').splitlines():
            if not line:continue
            for item in json.loads(line)['pending']:
                for n in range(item[0],item[1]+1):
                    b=(n,n,*item[2:8])
                    if b in seen:continue
                    seen.add(b);r=radial_bound(b,op.panels);counts[r['reason'],r['closed']]+=1
                    if r['closed']:
                        if op.rules:
                            rows.append(dict(root=b,band=b[:2],index=len(rows),pending=[],certified=True,nodes=1,
                                  methods={r['reason']:1},settings=dict(algorithm='weighted-angular-rational-1',
                                  target=[1,1],panels=op.panels),rational_certificate=r))
                        else:rows.append(dict(box=b,**r))
    op.output.parent.mkdir(exist_ok=True,parents=True)
    op.output.write_text(''.join(json.dumps(row)+'\n' for row in rows),encoding='utf8')
    print(json.dumps(dict(tested=len(seen),closed=len(rows),
          methods={str(k):v for k,v in counts.items()})),flush=True)


if __name__=='__main__':main()
