"""Cover the normalized near-boundary strip without dividing by 1-a."""
import argparse,json
from outward import I
from hurwitz_radial import test


def trace_loss(N,a,y,dt):
    e=I(0,2);h=dt*(2-dt)
    for _ in range(7):
        loss=(h*(y+N*(1-a*(1-e)/2).sq())/3-dt)/a
        if loss.h<0:return None
        e=I(0,min(e.h,loss.h))
    return e


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('lo',type=int);p.add_argument('hi',type=int)
    p.add_argument('--step',type=int,default=7);p.add_argument('--order',type=int,default=7);o=p.parse_args()
    for l in range(o.lo,o.hi+1,o.step):
        n=min(l+o.step-1,o.hi);N=I(l,n);top=1+(n-1)/4
        edges=sorted(set([float((I(21)/20).l),top]+[v for v in (1.12,1.3,1.6,2.2,3.2,4.7,7.,10.,14.,18.) if v<top]))
        for yl,yh in zip(edges[:-1],edges[1:]):
            y=I(yl,yh);yes=False
            for j in range(7,29):
                dt=I(0,2.**(-j));a=1-dt;e=trace_loss(N,a,y,dt)
                if e is None:yes=True;info={'method':'real trace'};break
                yes,info=test(N,a,y,1-e,o.order,delta=dt)
                if yes:break
            print(json.dumps(dict(N=[l,n],Y=[yl,yh],certified=bool(yes),exponent=j,**info)),flush=True)
