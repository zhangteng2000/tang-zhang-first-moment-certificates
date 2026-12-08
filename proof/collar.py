"""Exclude a full closed interval in delta=1-a directly, including zero."""
from contact import detailed
from outward import I
import argparse
import json


def check(N,delta,Y,nr=60,nc=46):
    N=I(N);delta=I(delta);Y=I(Y)
    # 3(1-a*x)<=h[Y+N(1-a*x/2)^2].  First obtain x from below using
    # |x|<=1, then successively improve the right side with that bound.
    a=1-delta;h=delta*(2-delta);x=I(-1,1)
    for _ in range(5):
        loss=(h*(Y+N*(1-a*x/2).sq())/3-delta)/a
        x=I(max(x.l,(1-loss).l),1.)
    E=I(0,max(0.,float((N*loss).h)))
    return detailed(N,a,I(1),Y,x,nr,nc,delta,E)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('power',type=int)
    p.add_argument('--N',type=int,nargs=2,default=[20,79]);p.add_argument('--nr',type=int,default=60)
    p.add_argument('--nc',type=int,default=46);o=p.parse_args()
    Ns=I(*o.N);hi=1+(Ns.h-1)/4
    edges=sorted(set(max(1.05,min(hi,r)) for r in [1.05,1.125,1.25,1.5,2,3,4,6,9,13,18,hi]))
    for l,r in zip(edges[:-1],edges[1:]):
        y=I(I(l).l if l>1.05 else (I(21)/20).l,r)
        ans=check(Ns,I(0,2.**(-o.power)),y,o.nr,o.nc)
        print(json.dumps([o.N,o.power,l,r,ans]),flush=True)
