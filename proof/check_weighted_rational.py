"""A separate Fraction-based Darboux bound and exact checks of the angular-mass identity."""
import argparse
from fractions import Fraction as F
from math import isqrt, prod
import json
from pathlib import Path
from random import Random

from weighted_radial_exact import radial_bound

UNIT=1<<104
EXAMPLE=(71,71,F(235,256),F(59,64),F(15,2),F(17,2),F(27,32),F(1))

def low_sqrt(v):
    return F(isqrt(v.numerator*UNIT**2//v.denominator),UNIT)

def accept_upper(v):
    return F(-(-v.numerator*UNIT//v.denominator),UNIT)

def independent(box,panels):
    n=box[0];a,b,y,Y,x,X=map(F,box[2:])
    x=max(F(0),x)
    if X<0 or x>1 or Y<1 or b==0:return None
    k=b/(1+b)
    if y>1+(n-1)*k*k:return None
    r=low_sqrt((n-1)*max(F(0),y-1));d=r/(n-1)
    def B(t):return (1+r*t)*(1-d*t)**(n-1)
    c=min(F(5,4),min(F(1),low_sqrt(max(F(0),1-2*a*x+b*b))+F(1,UNIT))+b-a*a)
    integrand=F(0)
    for j in range(panels):
        t,u=F(j,panels),F(j+1,panels)
        mass=1-min(t*(1-t),u*(1-u))*r*d/((1+r*u)*(1-d*t))
        delta=(1-x)/(1-k*u*x)
        W=mass**2-max(F(0),mass-delta)**2
        integrand+=accept_upper((u*u-t*t)*B(t)*W/2)
    return 1-b*b,accept_upper(c*B(1)+b*b*n*integrand)

def identity_trials():
    rand=Random(794251);checked=0
    for n in (4,7,12,21):
        for a in (F(3,5),F(4,5),F(19,20)):
            for j in range(12):
                r=[F(1)+F(rand.randrange(-3,4),20) for _ in range(n-1)]
                r.append(n-sum(r))
                if min(r)<1/(1+a):continue
                re=[];im=[]
                for size in r:
                    candidates=[F(v,20) for v in range(-25,26)]
                    rand.shuffle(candidates)
                    for z in candidates:
                        v=size*(1-z*z)/(1+z*z);w=size*2*z/(1+z*z)
                        if 1-2*a*v+a*a*size*size<=size*size:
                            re.append(v);im.append(w);break
                    else:raise ValueError('no feasible phase')
                x=sum(re)/n;y=sum(v*v for v in r)/n
                assert 0<=x<=1
                rho=low_sqrt((n-1)*(y-1))
                for t in (F(0),F(1,16),F(1,4),F(1,2),F(7,8),F(1)):
                    f=[1+t*(v-1) for v in r];g=prod(f)
                    A=sum(v/k for v,k in zip(r,f))/n
                    vr=sum(v/k for v,k in zip(re,f))/n
                    vi=sum(v/k for v,k in zip(im,f))/n
                    spread=A*A-vr*vr-vi*vi
                    pairs=sum(2*(r[i]*r[k]-re[i]*re[k]-im[i]*im[k])*g/(f[i]*f[k])
                              for i in range(n) for k in range(i))
                    cap=1-t*(1-t)*rho*rho/((n-1)*(1+rho*t)*(1-rho*t/(n-1)))
                    deficit=(1-x)/(1-a*t*x/(1+a))
                    assert pairs==n*n*g*spread and A<=cap and 0<=spread<=cap*cap-max(0,cap-deficit)**2
                    checked+=1
    return checked

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path);p.add_argument('--limit',type=int)
    p.add_argument('--out',type=Path)
    opts=p.parse_args()
    boxes=[(EXAMPLE,64)]
    if opts.input:
        data=[json.loads(s) for s in opts.input.read_text(encoding='utf-8-sig').splitlines() if s]
        if opts.limit is not None and len(data)>opts.limit:
            data=Random(384621).sample(data,opts.limit)
        for r in data:
            box=tuple(r.get('root',r.get('box')))
            cfg=r.get('rational_certificate',r)
            boxes.append((box,cfg.get('panels',r.get('settings',{}).get('panels',64))))
    verified=0
    for b,k in boxes:
        base=radial_bound(b,k);assert base['closed']
        alternative=independent(b,2*k)
        if base['reason']=='weighted angular integral':
            assert alternative is not None
            lo,hi=alternative
            assert hi<=F(base['upper_right'],base['denominator'])<F(base['lower_left'],base['denominator'])<=lo
        verified+=1
    v=radial_bound(EXAMPLE,64)
    assert v['upper_right']==7500145370535513 and F(v['lower_left'],v['denominator'])==F(615,4096)
    out=dict(independent_intervals=verified,exact_identity_trials=identity_trials(),
             example_upper_numerator=v['upper_right'],example_denominator=v['denominator'])
    if opts.out:opts.out.write_text(json.dumps(out)+'\n',encoding='utf8')
    print(json.dumps(out),flush=True)

if __name__=='__main__':main()
