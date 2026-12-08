"""Poisson test with the signed linear term removed before interval evaluation."""
from outer_verify import I,np,linprog,decimal_box


def detailed(N,a,s,y,x,nr=65,nc=48,delta=None,energy_bound=None):
    N=I(N);a=I(a);s=I(s);y=I(y);x=I(x)
    E=N*(s-x);ell=1/(1+a);dl=1-a if delta is None else I(delta)
    h=dl*(2-dl)
    if energy_bound is not None:E=I(energy_bound)
    R=(N*s-(N-1)*ell).mn(s+((N-1)*(y-s.sq()).pos()).sqrt())
    if E.h>=.207:return False,{'method':'contact multiplicity'}
    rnodes=np.unique(np.clip(np.r_[np.geomspace(ell.l,R.h,nr),np.linspace(ell.l,R.h,nr),s.l,1.,1/a.h],ell.l,R.h))
    r=I(rnodes[:-1],rnodes[1:]);eta=a-1/r
    et2=eta.sq().mn(1);on=(1-et2).pos()
    energy=E.mn(2*r).mn((r-(1-h*r.sq())/(2*a)).pos()).pos()
    V2=r.sq()
    A=np.array([r.l,-r.h,V2.l,-V2.h])
    b=np.array([s.h,-s.l,y.h,-y.l])
    def total(vals):
        vals=I(vals).h
        res=linprog(-vals,A_ub=A,b_ub=b,A_eq=[np.ones(len(vals))],b_eq=[1.],bounds=(0,None),method='highs')
        yy=np.maximum(0,-res.ineqlin.marginals) if res.success else np.zeros(4)
        cost=I(0);lev=I(0)
        for j in range(4):
            cost=cost+I(yy[j])*b[j];lev=lev+I(yy[j])*A[j]
        return N*(cost+np.max((I(vals)-lev).h))
    # Geometric mesh near the right endpoint, where the marked Poisson
    # term is most sensitive. These doubles are the exact partition edges.
    # Sources other than the mark satisfy |d|<=max(R,N*s/2).
    # For a right contact xi, delta^2+2*a*(1-Re xi)>=1/max(...)^2.
    dmax=R.mx(N*s/2)
    umin=max(0.,float(((1/dmax.sq()-dl.sq())/(2*a)).l))
    if umin>1:return True,{'method':'contact separation','minimum':umin}
    en=np.unique(np.clip(np.r_[umin,np.geomspace(max(2.**-52,min(1.e-4,max(umin,dl.l**2))),1,nc),np.linspace(0,1,nc//2+1)],umin,1))
    # If s=1, reverse Minkowski and the maximum-radius bound give
    # sum eta^2 >= N( sqrt(V)/(1+sqrt((N-1)V)) - delta )_+^2.
    # The fraction before subtracting delta increases with V.
    Lmin=I(0)
    if s.l==1 and s.h==1 and y.l>1:
        vmin=I(y.l)-1
        if vmin.l>0:
            Lmin=N*(1/(1/vmin.sqrt()+(N-1).sqrt())-dl).pos().sq()
    worst=-np.inf
    for l,rh in zip(en[:-1],en[1:]):
        u=I(l,rh);c=1-u;sn2=u*(2-u)
        dam=(1+et2-2*c*eta).mx((1-eta).sq()+2*u*eta).mx((eta-c).sq()+sn2)
        if np.min(dam.l)<=0:return False,{'method':'radial pole'}
        Z=dam.sqrt()
        share=(2*energy/(r*r.sq()*dam)).pos().sqrt()
        if np.max(share.h)>=1:return False,{'method':'perturbed pole','u':[l,rh]}
        alpha=2/(r.sq()*dam)+4/(r*r.sq()*Z*dam*(1-share))
        b2=8*on.sq()*sn2/(r*r.sq()*dam.sq().sq())
        radial=2*u*et2/(1+et2)
        otherloss=2*c*dl*(r-s).sq()/((1+dl*s).sq()*(1+dl*r))
        # Chord gap of the convex Poisson kernel in c.
        otherloss=otherloss+4*c*u*et2*on/((1+et2)*(1-eta).sq()*dam)
        fixed=2*N*c*((1-s)+dl*s)/(1+dl*s)+2*h/(dl.sq()+2*a*u)
        A0=float(np.max(alpha.h));B0=float(total(b2).h)
        opt=max(1.,(max(0.,B0)/(4*max(1.e-45,float(E.h))))**.5)
        probes=[A0+opt*scale for scale in (.35,.65,1.,1.6,3.,6.)]
        best=np.inf
        for t in probes:
            if t<=A0:continue
            residual=b2/(4*(I(t)-alpha))-otherloss
            bound=total(residual-radial)
            if Lmin.l>0:bound=bound.mn(total(residual)-u*Lmin)
            score=(I(t)*E+bound-fixed).h
            best=min(best,float(score))
        worst=max(worst,best)
        if best>=0:return False,{'method':'radial contact','u':[l,rh],'excess':best}
    return True,{'method':'radial contact','excess':worst}


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int);p.add_argument('a',type=float);p.add_argument('y',type=float);p.add_argument('x',type=float)
    p.add_argument('--s',type=float,default=1.);p.add_argument('--nr',type=int,default=65);p.add_argument('--nc',type=int,default=48)
    opt=p.parse_args();B=lambda v:decimal_box(v,v)
    print(detailed(opt.N,B(opt.a),B(opt.s),B(opt.y),B(opt.x),opt.nr,opt.nc),flush=True)
