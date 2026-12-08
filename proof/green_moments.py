"""Tagged-factor product bounds and Green multipliers matched to complex power sums."""
from outward import I,upper_exp
from warm_lp import program,pair
from outer_verify import np


class C:
    def __init__(self,re=0,im=0):self.r,self.i=I(re),I(im)
    def __add__(self,z):
        if not isinstance(z,C):z=C(z)
        return C(self.r+z.r,self.i+z.i)
    __radd__=__add__
    def __neg__(self):return C(-self.r,-self.i)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        if not isinstance(z,C):return C(self.r*z,self.i*z)
        return C(self.r*z.r-self.i*z.i,self.r*z.i+self.i*z.r)
    __rmul__=__mul__
    def mag2(self):return self.r.sq()+self.i.sq()
    def mag(self):return self.mag2().pos().sqrt()
    def div(self,z):
        den=z.mag2()
        if den.l<=0:raise ZeroDivisionError()
        prod=self*C(z.r,-z.i)
        return C(prod.r/den,prod.i/den)


def means(o,f):
    def estimate(z):return I((-I(o.upper_total((-z).h,0))/o.N).l,(I(o.upper_total(z.h,0))/o.N).h)
    return C(estimate(f.r),estimate(f.i))


def powers(o):
    n=len(o.r.l)//2;sn=I(np.r_[np.ones(n),-np.ones(n)])
    w=sn*o.imag;v=o.vp
    c=C(I((v.h+v.l)/2),I((w.h+w.l)/2));dz=C(o.v,o.w)-c
    rd=(C(v,w)-c).mag()
    out=[]
    for k in (2,3):
        ck=c*c if k==3 else c
        main=ck*c+ck*dz*k
        err=rd.sq() if k==2 else (3*c.mag()+rd)*rd.sq()
        pad=I(-err.h,err.h)
        val=C(main.r+pad,main.i+pad)
        if k==2:
            verr=(I(v.h)-v.l).sq()/4
            v2=I((o.v.sq()-verr).l,o.v.sq().h)
            alt=2*v2-o.sqv
            # Independent coefficient systems: select only by whole cells.
            def sel(a,b):
                ll=(a.l.reshape(-1,4).mean(1)>b.l.reshape(-1,4).mean(1)).repeat(4)
                hh=(a.h.reshape(-1,4).mean(1)<b.h.reshape(-1,4).mean(1)).repeat(4)
                return I(np.where(ll,a.l,b.l),np.where(hh,a.h,b.h))
            val.r=sel(val.r,alt)
        out.append(val)
    return out


def tagged(o,logs,k=1):
    N=o.N;h=program(o,k);c=np.zeros(len(h.cols));c[:len(logs)]=-logs
    sol=h.solve(c);dual=h.dual(sol)
    pc=I(0);qc=I(np.zeros(len(logs)));dc=I(0)
    for i in np.flatnonzero(dual>0):
        u=I(dual[i]);pc=pc+u*o.b[i];qc=qc+u*o.A[i]
        if pair(o):dc=dc+u*o.D[i]
    first=float(np.max((I(logs)-qc).h));C0=N*(pc+first)-first
    if pair(o):
        gain=np.broadcast_to((-dc).h,o.rd.h.shape)
        g=float(np.max(gain[:o.gen]));c=float(np.max(gain[o.gen:]));C0=N*(pc+first+g)-first+2*(I(c)-g)
    # For each particular deleted root, average C0-qc over its very
    # same barycentric coordinates. This yields its individual bound.
    return (C0-qc).h


def choose_cells(first,second):
    z=np.broadcast_to(np.asarray(second),first.shape)
    use=(first.reshape(-1,4).mean(axis=1)<=z.reshape(-1,4).mean(axis=1)).repeat(4)
    return np.where(use,first,z)


def radau_cond(o,tau):
    N=o.N;M=N-1;s=o.s;y=o.y;a=o.a
    r=o.rp;v=o.vp;ell=1/(1+a);var=(y-s.sq()).pos();Bmax=float(np.max(r.h))
    R2=(s+((N-2)*var/2).pos().sqrt()).mn(ell+N*(s-ell)/2)
    B=I(np.where(r.l>R2.h,min(R2.h,Bmax),Bmax))
    mean=s+(s-r)/M;my=y+(y-r.sq())/M
    m=(mean.l+mean.h)/2;vs=np.maximum(0.,(my.l+my.h)*.5-m*m)
    u=I(np.clip(m-vs/np.maximum(B.h-m,2.**-28),ell.l,B.h))
    f=(1+tau*(u-1));tt=tau/f
    tl=I(tau.l)/(1+I(tau.l)*(u-1));D=(N*((y-s.sq())+(s-u).sq())-(r-u).sq()).pos()
    b=(B-u).pos();C=tl.sq()/(2*(1+2*tl*b/3))
    z=tl*b;good=z.l>2.**-10
    den=I(np.where(good,b.sq().l,1.),np.where(good,b.sq().h,1.))
    exact=(z-(1+z).log())/den;C=C.mx(I(np.where(good,exact.l,0.)))
    rb=M*f.log()+tt*(N*(s-u)+u-r)-C*D
    A=(N*(s-1+a*o.x)-(r-1+a*v)).pos();H=1-a.sq()
    Bsum=(N*(H*y+2*a*o.x-1)-(H*r.sq()+2*a*v-1)).pos()
    denmax=(1+tau*(B-1)).sq()
    Ainv=A/denmax;Binv=Bsum/denmax
    # Jensen with weights A_i, then Cauchy on sum r_i*Re q_i.
    mysum=(N*y-r.sq()).pos();restR=N*s-r;restX=N*o.x-v
    rat=1+1/M
    vr=(N*(y-s.sq())-rat*(r-s).sq()).pos();vx=(N*(y-o.x.sq())-(r.sq()-v.sq()).pos()-rat*(v-o.x).sq()).pos()
    rv=(M*mean*(o.x+(o.x-v)/M)+(vr*vx).pos().sqrt()).mn(mysum)
    Ar=(N*(y-s)-(r.sq()-r)+a*rv).pos()
    Br=(N*(H*B*y-s)+r-H*B*r.sq()+2*a*rv).pos()
    for name,mass,first in [('a',A,Ar),('b',Bsum,Br)]:
        den=((1-tau)*mass+tau*first).sq()
        good=den.h>2.**-60
        safe=I(np.where(good,den.h,1.))
        weighted=mass.sq()*mass/safe
        gain=I(np.where(good,weighted.l,0.))
        if name=='a':Ainv=Ainv.mx(gain)
        else:Binv=Binv.mx(gain)
    return (rb-tau*(1-tau)*Ainv-tau.sq()*Binv/2).h


def requirements(o,panels,dual_modes=(1,0)):
    a=o.a;ts=np.linspace(0,1,panels+1)**1.55;ob=[]
    for l,r in zip(ts[:-1],ts[1:]):
        tau=I(l,r);w=a*tau;logs=o.log_factor(w)
        # Conditional AM--GM on the remaining N-1 factors in both the
        # linear (radial interpolation) and the squared-modulus envelopes.
        M=o.N-1
        avg=1+tau*(o.s-1+(o.s-o.rp)/M)
        av2=1-2*w*(o.x+(o.x-o.vp)/M)+w.sq()*(o.y+(o.y-o.rp.sq())/M)
        byrad=M*I(np.maximum(avg.h,2.**-90)).log()
        byvar=M*I(np.maximum(av2.h,2.**-90)).log()/2
        logs_deleted=np.minimum(np.minimum(byrad.h,byvar.h),radau_cond(o,tau))
        for mode in dual_modes:
            candidate=tagged(o,logs,mode)
            logs_deleted=choose_cells(logs_deleted,candidate)
        weight=expvec((I(logs_deleted)+2*o.logr).h)
        ob.append((a*I(l),a*I(r),weight))
    return ob


def first(o,panels=25,modes=(1,0),extra=False):
    if o.infeasible():return True,{'method':'tagged domain'}
    N=o.N;n=N+1;a=o.a;s=o.s;y=o.y
    pp=I(upper_exp(min((N*s.log()).h,o.upper_total(o.logr.h,0))))
    U=((y-s.sq()).pos()/(N-1)).sqrt()
    if (s-U).l>0:pp=pp.mn(upper_exp(((s+(N-1)*U).log()+(N-1)*(s-U).log()).h))
    fe=I(upper_exp(o.upper_total(o.log_factor(a),0))).mn(pp)
    mm=s if not hasattr(o,'im') else (o.x.sq()+o.im.sq()).sqrt().mn(s)
    pro=I(0)
    for lo,hi,weight in requirements(o,panels,modes):
        pro=pro+(hi.sq()-lo.sq())/2*weight
    score=(fe+N*mm*a*pp/n+o.upper_total(pro.h,0)).h
    return bool(score<1),{'method':'tagged derivative','upper':float(score)}


def run(o,panels=24,split=0):
    if o.infeasible():return True,{'method':'moment model domain'}
    mu=C(o.x,o.im);N=o.N;n=N+1;a=o.a;s=o.s;y=o.y
    pp=I(upper_exp(min((N*s.log()).h,o.upper_total(o.logr.h,0))))
    U=((y-s.sq()).pos()/(N-1)).sqrt()
    if (s-U).l>0:pp=pp.mn(upper_exp(((s+(N-1)*U).log()+(N-1)*(s-U).log()).h))
    fe=I(upper_exp(o.upper_total(o.log_factor(a),0))).mn(pp)
    jj=a*pp/n
    def limit(v,A):return C(I(max(v.r.l,-A),min(v.r.h,A)),I(max(v.i.l,-A),min(v.i.h,A)))
    coeff=powers(o);m2=limit(means(o,coeff[0]),y.h);m3=None
    ob=requirements(o,panels)
    pro=I(0)
    for lo,hi,weight in ob:
        pro=pro+(hi.sq()-lo.sq())/2*weight
    val=fe+N*mu.mag()*jj+I(o.upper_total(pro.h,0))
    if val.h<1:return True,{'method':'tagged first Green','upper':float(val.h)}
    def hooked(cs,L):
        sign=I(np.r_[np.ones(len(o.r.l)//2),-np.ones(len(o.r.l)//2)])
        qp=C(o.vp,sign*o.imag);k=len(cs)-1
        hp=cs[0];ha=cs[-1]
        for t in cs[1:]:hp=hp*qp+t
        for t in reversed(cs[:-1]):ha=ha*a+t
        w=hp.mag().h;sumg=I(np.zeros(len(w)))
        for lo,hi,weight in ob:
            if k==1:dt=(hi.sq()*hi-lo.sq()*lo)/3
            else:dt=(hi.sq().sq()-lo.sq().sq())/4
            sumg=sumg+dt*weight*I(w)
        return (ha.mag()*fe+L.mag()*jj+I(o.upper_total(sumg.h,0))).h
    candidates=[float(val.h)]
    try:
        c1=-m2.div(mu);val=hooked([C(1),c1],mu*N-c1);candidates.append(float(val))
        if val<1:return True,{'method':'matched first Green','upper':float(val)}
    except ZeroDivisionError:pass
    m3=limit(means(o,coeff[1]),(y*max(o.rp.h)).h);p1=mu*N;p2=m2*N;p3=m3*N
    try:
        denom=p1*p1+p2*2
        c1=-(p3*2+p1*p2).div(denom)
        c2=(p2*p2-p1*p3).div(denom)
        val=hooked([C(1),c1,c2],p1-c1);candidates.append(float(val))
        if val<1:return True,{'method':'matched quadratic Green','upper':float(val)}
    except ZeroDivisionError:pass
    return False,{'method':'matched Green','upper':min(candidates),'values':candidates,
        'm2':[float(m2.r.l),float(m2.r.h),float(m2.i.l),float(m2.i.h)]}


def expvec(vec):
    from outward import gp
    uniq,idx=np.unique(vec,return_inverse=True)
    with gp.context(precision=53,round=gp.RoundUp):
        vals=np.array([float(gp.exp(gp.mpfr(float(v)))) if v<701 else np.inf for v in uniq])
    return I(vals[idx].reshape(vec.shape))
