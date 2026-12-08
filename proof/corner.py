"""Moment bounds with barycentric interpolation on radial/angular cells.

For a physical point, one common convex combination of four vertices
represents r and Re(q) exactly. A square and a logarithm have explicit
one-sided interpolation errors. The optimizer proposes dual weights only.
"""
from outer_verify import Outer,I,np,decimal_box,upper_exp


class Corner(Outer):
    def __init__(self,N,a,s,y,x,ng=26,na=8,peak=None):
        self.N=N=I(N);self.a=a=I(a);self.s=s=I(s);self.y=y=I(y);self.x=x=I(x)
        n=N+1;h=1-a.sq();ell=1/(1+a)
        var=(y-s.sq()).pos()
        cap=(s+((N-1)*var).sqrt()).mn(N*s-(N-1)*ell)
        dl=1-a
        if dl.l>0:
            drift=N*(s-ell)+ell-ell*(1-(s-ell)/(1-a*x/2))/dl
            cap=cap.mn(drift)
        if cap.h<ell.l:
            self.empty_mesh=True
            return
        if peak is not None:cap=cap.mn(peak.h)
        cap=cap.mx(ell)
        ee=np.unique(np.clip(np.r_[np.linspace(ell.l,cap.h,ng),np.geomspace(ell.l,cap.h,ng),1.,s.l,1/(1-a.l)],ell.l,cap.h))
        low_r=[];high_r=[];ve=[]
        al=np.linspace(0,1,na+1)
        for l,r in zip(ee[:-1],ee[1:]):
            # Every feasible v lies above EACH of the following affine
            # interpolants. The disk parabola is concave in r, so its chord
            # is a lower bound for every fixed a in the box.
            def ends(f):
                return np.array([float(f(I(t)).l) for t in (l,r)])
            bottom=max([ends(lambda p:-p),ends(lambda p:(1-h*p.sq())/(2*a)),ends(lambda p:p-N*(s-x))],key=np.mean)
            top=min([np.array([l,r]),np.array([float(((N*(s-1+a*x)+1-I(t))/a).h) for t in (l,r)])],key=np.mean)
            # Avoid crossing linear sides by replacing the lower side at
            # the crossed end by the upper side; on the remaining feasible
            # part this is an enlargement when we decrease the lower side.
            if np.all(bottom>top):continue
            bottom=np.minimum(bottom,top)
            # Internal split curves may be any common representable values.
            levels=np.column_stack([np.linspace(bottom[j],top[j],na+1) for j in (0,1)])
            for j in range(na):
                low_r.append(l);high_r.append(r)
                ve.extend([levels[j,0],levels[j+1,0],levels[j,1],levels[j+1,1]])
        self.empty_mesh=not len(ve)
        if self.empty_mesh:return
        L=np.repeat(low_r,4);H=np.repeat(high_r,4)
        V=np.asarray(ve).reshape(-1,4)
        self.rp=I(L,H);self.vp=I(np.repeat(V.min(axis=1),4),np.repeat(V.max(axis=1),4))
        self.r=rv=I(np.column_stack([low_r,low_r,high_r,high_r]).ravel());self.v=vv=I(V.ravel())
        self.sqerr=(I(H)-I(L)).sq()/4
        self.sqv=I((rv.sq()-self.sqerr).l,rv.sq().h)
        self.logr=self.bounds(I(0),I(0),I(1),floor=ell.sq())/2
        self.delta=(self.rp-self.vp).pos()
        self.imag=((self.rp+self.vp).pos()*self.delta).sqrt().pos()
        self.ineq=[];self.rhs=[]
        def le(f,b):
            self.ineq.append(np.broadcast_to(I(f).l,rv.l.shape))
            self.rhs.append(float(I(b).h))
        def ge(f,b):le(-I(f),-I(b))
        def between(f,b):le(f,b);ge(f,b)
        between(rv,s);between(self.sqv,y);between(vv,x)
        refl=self.bounds(a.sq(),2*a*h,h.sq(),floor=1)/2
        def logmean(c):
            # log(1+Nc)/N decreases on N>0 for c>=0.
            c=I(c).pos();large=I(N.h);small=I(N.l)
            return I(((1+large*c).log()/large).l,((1+small*c).log()/small).h)
        ge(refl,logmean(h*(1-a*x/2)))
        db=(1-a)*((1-a)+(1+a)/n)/a;B=2+db
        root=(db*(B+2)).sqrt();self.gamma=ga=2/(B+root)
        scale=(1-a)+a*(db+root)/(B+root)
        shift=a/(n+1/scale) if scale.l>0 else a*scale/(1+n*scale)
        num=self.bounds(I(1),-2*shift,shift.sq(),floor=(1-shift*self.rp).pos().sq())
        den=self.bounds(ga.sq(),2*ga*scale,scale.sq(),floor=((1+ga)/(1+a)).sq())
        self.logH=(num-den)/2;self.offset=(1+N*scale).log()
        le(self.logH,-logmean(scale))
        raw=(1-a*x)/(h*ell.sq())-1
        ge(self.logr,ell.log()+logmean(I(1))+logmean(raw.pos())/2)
        # Forced contact mass contributes two units of Jensen entropy.
        ge(self.logr,ell.log()+logmean(I(1))+(2*(1+a).log()-(1+a.sq()).log())/N)
        ii=1/self.rp.sq();ri=self.vp*ii
        ge(2*a*ri-ii,-(1-1/n)*h+var/((N-1)*cap.sq().sq()))
        ge(ri,(3-a)/n-(1-a));le(ri,1+a-(3+a)/n)
        if peak is not None:ge((self.rp.h>=peak.l).astype(float),1/N)
        for k in (2,3,4,6,9,15,23):
            if k>N.l:continue
            kth=(s+((N-k)*var/k).sqrt()).mn(ell+N*(s-ell)/k)
            le((self.rp.l>kth.h).astype(float),(k-1)/N)
        self.A=np.asarray(self.ineq);self.b=np.asarray(self.rhs);self.lp={};self.nrep=(N.l+N.h)*.5

    def bounds(self,b0,b1,b2,floor=None,upper_only=False):
        # b2>=0. At a point of a cell, B=b0+b1 v+b2 r^2 equals its
        # common vertex average minus b2*e, where 0<=e<=sqerr.
        raw=b0+b1*self.vp+b2*self.rp.sq()
        val=b0+b1*self.v+b2*self.r.sq()
        if floor is not None:raw=raw.mx(floor)
        hi=np.maximum(2.**-90,raw.h)
        lo=np.maximum(0,raw.l)
        # Any positive dyadic anchor gives a valid logarithm tangent.
        anch=I(np.maximum(hi*.30,(hi+lo)*.5))
        ub=anch.log()+(val-anch)/anch
        if upper_only:return ub.h
        if np.any(lo<=0):raise ArithmeticError('positive lower logarithmic chord required')
        # A nondegenerate enclosing scalar interval makes the chord stable.
        L=I(np.nextafter(lo*(1-1.e-10),0))
        H=I(np.nextafter(hi*(1+1.e-10),np.inf))
        inc=(H.log()-L.log())/(H-L)
        lb=L.log()+inc*(val-b2*self.sqerr-L)
        return I(lb.l,ub.h)

    def log_factor(self,u):
        # For fixed q the modulus is convex on the time interval. The
        # maximum of the endpoint tangents is convex in vertex weights.
        v=[]
        for t in (I(u.l),I(u.h)):
            val=self.bounds(I(1),-2*t,t.sq(),floor=(1-t*self.rp).sq()+2*t*self.delta,upper_only=True)
            v.append(val)
        return (I(np.maximum(v[0],v[1]))/2).h

    def reflected(self,panels=22):
        if self.infeasible():return True,{'method':'reflection domain'}
        a,s,N,x,y=self.a,self.s,self.N,self.x,self.y
        h=1-a.sq();en=1-np.linspace(1,0,panels+1)**2
        total=I(0)
        st=((y-s.sq()).pos()/(N-1)).sqrt()
        low=s-st;high=s+(N-1)*st
        cap=I(float(np.max(self.rp.h)))
        for l,r in zip(en[:-1],en[1:]):
            logs=[]
            for t in (I(l),I(r)):
                ht=h*t
                logs.append(self.bounds(a.sq(),2*a*ht,ht.sq(),upper_only=True))
            upper=I(upper_exp((I(self.upper_total(np.maximum(*logs),0))/2).h))
            t=I(l,r)
            if low.l>=0:
                rad=(a+h*I(r)*high).log()+(N-1)*(a+h*I(r)*low).log()
                rad=rad-a*h*t*N*(s-x)/(a+h*t*cap).sq()
                upper=upper.mn(upper_exp(rad.h))
            total=total+(I(r)-I(l))*upper
            if total.l>=1:return False,{'method':'reflection'}
        return total.h<1,{'method':'reflected integral','upper':float(total.h)}

    def reflected_coordinates(self):
        a=self.a;h=1-a.sq()
        v,r=self.vp,self.rp
        D=(a.sq()+2*a*h*v+h.sq()*r.sq()).mx(1)
        T=a+h*v;W=(T/D).mx(-1).mn(1)
        # First-order interpolation retains covariance with the exact trace.
        D0=I((D.l+D.h)*.5);T0=I((T.l+T.h)*.5)
        dD=D-D0;dT=T-T0
        absD=I(np.maximum(-dD.l,dD.h));absT=I(np.maximum(-dT.l,dT.h));absT0=I(np.abs(T0.l))
        err=absD*absT/(D0*I(D.l))+absT0*absD.sq()/(D0.sq()*I(D.l))
        vs=a+h*self.v;ds=a.sq()+2*a*h*self.v+h.sq()*self.r.sq()
        base=vs/D0-T0*(ds-D0)/D0.sq()+T0*h.sq()*I(0,self.sqerr.h)/D0.sq()
        Wtight=I((base-err).l,(base+err).h)
        # Pick a single admissible coefficient scheme for each physical cell.
        sh=(-1,4)
        lb=(Wtight.l.reshape(sh).mean(axis=1)>W.l.reshape(sh).mean(axis=1)).repeat(4)
        ub=(Wtight.h.reshape(sh).mean(axis=1)<W.h.reshape(sh).mean(axis=1)).repeat(4)
        W=I(np.where(lb,Wtight.l,W.l),np.where(ub,Wtight.h,W.h))
        return W,T,D

    def imag_coeff(self):
        """Affine upper and lower coefficients for sqrt(r^2-v^2)."""
        rv=self.r;vv=self.v
        ratio=vv/rv
        left=I(np.maximum(-1.,np.minimum(1.,ratio.l.reshape(-1,4).min(axis=1))).repeat(4))
        right=I(np.maximum(-1.,np.minimum(1.,ratio.h.reshape(-1,4).max(axis=1))).repeat(4))
        sl=(1-left.sq()).pos().sqrt().pos();sr=(1-right.sq()).pos().sqrt().pos()
        div=sl+sr;ok=div.l>2.**-36
        den=I(np.where(ok,div.l,1.),np.where(ok,div.h,1.))
        slope=-(left+right)/den
        bottom=sl*rv+slope*(vv-left*rv)
        low=np.where(ok,bottom.l,0.)
        m=I(np.clip((left.l+right.h)*.5,-1+2.**-30,1-2.**-30))
        top=(rv-m*vv)/(1-m.sq()).sqrt()
        choose=lambda b:b.reshape(-1,4).mean(axis=1).repeat(4)
        return I(np.where(choose(low)>choose(self.imag.l),low,self.imag.l),
                 np.where(choose(top.h)<choose(self.imag.h),top.h,self.imag.h))

    def transformed(self,imag=None,install=False,logK=None):
        """Compare the bounded critical and source reciprocal reflections."""
        if self.infeasible():return True,{'method':'reflection domain'}
        a,s,N,y,x=self.a,self.s,self.N,self.y,self.x;n=N+1;h=1-a.sq()
        # For u_i=(a-z_i)/(1-a*z_i), w_j=(a-zeta_j)/(1-a*zeta_j),
        # E w - E u=(a E u^2-E u)/(n-aN E u).
        W,T,D=self.reflected_coordinates()
        logF=self.bounds(a.sq(),2*a*h,h.sq(),floor=1)/2
        PF=I(upper_exp(self.upper_total(logF.h,0)))
        den=(n-a*N).l
        Wr=(I(self.upper_total(W.h,0))/N).h
        Wl=(-I(self.upper_total((-W).h,0))/N).l
        ar=I(-1,1);one=1-1/N
        for _ in range(8):
            K=PF/den
            if logK is not None:K=K.mn(upper_exp(logK.h))
            if K.h<1:return True,{'method':'reflected product'}
            K=I(max(1.,float(K.h)))
            src=(K-1/K)/N
            alpha=(1-2*a*ar+a.sq()).pos().sqrt()/den
            # |E u^2-(E u)^2| <= 1-|E u|^2.  Hence the reflected mean
            # differs from (1-1/N) E u by at most the next quantity.
            drift=(1/N+a*(1-ar.sq()).pos())/den
            ar=I(max(ar.l,(I(Wl)-alpha).l,(a+h*x/2-src).l,((I(Wl)-drift)/one).l),
                 min(ar.h,(I(Wr)+alpha).h,(a+h*x/2+src).h,((I(Wr)+drift)/one).h))
            if ar.l>ar.h:return True,{'method':'reflected trace'}
            den=(n-a*N*ar).l
        K=PF/den
        if logK is not None:K=K.mn(upper_exp(logK.h))
        if K.h<1:return True,{'method':'reflected product'}
        K=I(max(1.,float(K.h)))
        src=(K-1/K)/N
        alpha=(1-2*a*ar+a.sq()).pos().sqrt()/den
        lim=src+alpha
        A=[(W-h*self.v/2).l,(-W+h*self.v/2).l]
        b=[(a+lim).h,(-a+lim).h]
        drift=(1/N+a*(1-ar.sq()).pos())/den
        A.extend([(W-one*h*self.v/2).l,(-W+one*h*self.v/2).l])
        b.extend([(one*(a+src)+drift).h,(one*(-a+src)+drift).h])
        if logK is not None:
            # |n-a N E u| is bounded using both components and |Eu|<=1.
            den2hi=(n.sq()-2*n*a*N*ar+(a*N).sq()).pos()
            A.extend([(-logF).l,logF.l])
            b.extend([(-(logK+I(den).log())/N).h,((logK+den2hi.log()/2)/N).h])
        # Second powers follow from the next coefficient of the log ratio.
        # All reflected roots have modulus <=1.
        Wr2=(2*(T/D).sq()-1/D).mx(-1).mn(1)
        im2=(s.sq()-x.sq()).pos()
        if imag is not None:im2=I(imag).sq()
        else:im2=I(0,min(im2.h,((s.sq()-(1-a*x).sq()).pos()/a.sq()).h))
        rhs=a.sq()+a*h*x-h.sq()*N*(x.sq()-im2)/12
        eps2=2*alpha+N*alpha.sq()+(K.sq()-1/K.sq())/N
        q2=2*self.vp.sq()-self.rp.sq()
        B=Wr2-h.sq()*q2/3
        A.extend([B.l,(-B).l]);b.extend([(rhs+eps2).h,(-rhs+eps2).h])
        tmpA,tmpb,tmplp=self.A,self.b,self.lp
        self.A=np.vstack([self.A]+A);self.b=np.r_[self.b,b];self.lp={}
        yes=self.infeasible()
        if not install:self.A,self.b,self.lp=tmpA,tmpb,tmplp
        return yes,{'method':'reflected moments','K':float(K.h),'alpha':[float(ar.l),float(ar.h)],'loss':float(lim.h)}

    def reflected_sweep(self,parts=7,panels=12,run_integral=True):
        yes,info=self.transformed(install=True)
        if yes:return yes,info
        if run_integral:
            yes,test=self.verify(panels)
            if yes:return yes,test
        cap=I(info['K']).log().h
        edges=np.linspace(0,max(float(cap),2.**-48),parts+1)
        A,b,lp=self.A,self.b,self.lp
        pending=[]
        for l,r in zip(edges[:-1],edges[1:]):
            self.A,self.b,self.lp=A,b,lp
            yes,w=self.transformed(install=True,logK=I(l,r))
            if not yes and run_integral:yes,w=self.verify(panels)
            if not yes:pending.append([float(l),float(r)])
        self.A,self.b,self.lp=A,b,lp
        return not pending,{'method':'reflected product subdivision','open':pending,'K':info['K']}

    def infeasible(self):
        if self.empty_mesh:return True
        return super().infeasible()


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int);p.add_argument('a',type=float);p.add_argument('s',type=float);p.add_argument('y',type=float);p.add_argument('x',type=float)
    p.add_argument('--ng',type=int,default=24);p.add_argument('--na',type=int,default=7);p.add_argument('--panels',type=int,default=22)
    args=p.parse_args();b=lambda v:decimal_box(v,v)
    o=Corner(args.N,b(args.a),b(args.s),b(args.y),b(args.x),args.ng,args.na)
    print(o.verify(args.panels),flush=True)
