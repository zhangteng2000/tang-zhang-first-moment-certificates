"""A quantitative third Newton-inequality test near the marked boundary."""
from outward import I
import argparse,json


def test(N,a,y,x=None,delta=None):
    N=I(N);a=I(a);y=I(y);delta=1-a if delta is None else I(delta)
    if a.l<=0 or N.l<=2:return False,{}
    h=delta*(2-delta);k=1+a;ell=1/k;n=N+1;M=N-1
    x=I(-1,1) if x is None else I(x);eloss=I(0,max(0.,float((1-x).h)))
    for _ in range(6):
        # Work in e=1-x to avoid a loss of precision at delta=0.
        upper=((h*(y+N*(1-a*(1-eloss)/2).sq())/3-delta)/a).h
        if upper<0:return True,{'method':'Newton trace'}
        eloss=I(eloss.l,min(eloss.h,upper))
    e=eloss;R=(1+(M*(y-1).pos()).sqrt()).mn(N-M*ell)
    Vmax=1+k*R.mx(N/2)
    alpha=-(delta+k*e)/2
    beta2=k.sq()*(e*(2-e)).pos()/4
    beta=beta2.sqrt().pos()
    m2=I(0,Vmax.sq().h);Ecr2=(k*(1-e)-1).sq()-2*k.sq()*R*e
    for _ in range(5):
        den=1-2*Vmax*delta
        if den.l>0:
            bound=(N*(1+alpha.sq())+2*n*alpha-Ecr2)/(3*den)
            if bound.h<0:return True,{'method':'Newton raw variance'}
            m2=m2.mn(I(0,bound.h));Vmax=Vmax.mn((N*m2).pos().sqrt())
    b1=(delta*m2+alpha).pos().mn(m2.pos().sqrt())
    # E |Re V| = 2E (Re V)_- + E Re V <= delta E|V|^2 + alpha.
    # The signed first power sum prevents cubic imaginary errors.
    aa=(-alpha).pos();M1=aa.sq()*aa+3*aa*beta2
    M2=3*(aa*m2+beta*2*Vmax*b1)/N
    M3=6*Vmax.sq()*b1/N.sq()
    C2=1+1/M;C3=C2*(1+2/(N-2))
    third=C3*(M1+M2+M3)
    direct=C3*(b1.sq()*b1+3*b1*m2);third=third.mn(direct)
    d=k*e;w2=k.sq()*(e*(2-e)).pos()
    err2=C2*(2*a*d+d.sq()+w2)
    err3=C3*(d*(3*a.sq()+3*a*d+d.sq())+3*(a+d)*w2)
    # The two units of compulsory contact mass keep the maximal-variance
    # endpoint out, even if the Y interval straddles it.
    ratio=(1+1/N)*k.sq()/((1+a.sq())*(a+1/N))
    keep=(ratio.log()/(a*M)).pos().mn(1)
    sec=(a.sq()-k.sq()*(y-1)/M).mx(a.sq()*keep*(2-keep)).pos()
    gap=sec*(delta+k.sq()*(y-1)/(a*M))
    diff=gap-(err2+err3+4*third+2*alpha)
    return diff.l>0,{'method':'third Newton gap','margin':float(diff.l),'gap':float(gap.l),
                       'critical_error':float((err2+err3).h),'raw_error':float((4*third).h),'e':float(e.h)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--lo',type=int,default=20);p.add_argument('--hi',type=int,default=79)
    p.add_argument('--all',action='store_true');p.add_argument('--power',type=int)
    o=p.parse_args();Ns=[(o.lo,o.hi)] if not o.all else [(u,u) for u in range(o.lo,o.hi+1)]
    for ns in Ns:
        N=I(*ns);top=1+(ns[1]-1)/4;edge=sorted(set([float((I(21)/20).l),top]+[t for t in (1.12,1.3,1.6,2.2,3.2,4.7,7.,10.,14.,18.) if t<top]))
        for l,r in zip(edge[:-1],edge[1:]):
            y=I(l,r);yes=False
            for j in ([o.power] if o.power is not None else range(5,45)):
                dt=I(0,2.**(-j));yes,info=test(N,1-dt,y,delta=dt)
                if yes:break
            print(json.dumps(dict(N=ns,Y=[l,r],exponent=j,certified=bool(yes),**info)),flush=True)
