"""Prove upper bounds on critical products by an interval outer relaxation.

The optimizer supplies trial nonnegative numbers. Every reported exclusion
uses a fresh interval evaluation of the resulting elementary dual inequalities.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'math_deps'))
import numpy as np
from scipy.optimize import linprog
from outward import I,dn,up,upper_exp,lower_exp,angle_rectangle,cos_lower,decimal_box


class Outer:
    def __init__(self,N,a,s,y,x,ng=39,na=10,peak=None):
        self.N=N=I(N);self.a=a=I(a);self.s=s=I(s);self.y=y=I(y);self.x=x=I(x)
        n=N+1;h=1-a.sq();ell=1/(1+a)
        var=(y-s.sq()).pos()
        cap=(s+((N-1)*var).sqrt()).mn(N*s-(N-1)*ell)
        if peak is not None:cap=cap.mn(peak.h)
        if cap.h<ell.l:raise ValueError('empty support')
        rr=np.unique(np.clip(np.r_[np.linspace(ell.l,cap.h,ng),np.geomspace(ell.l,cap.h,ng),1,s.l,1/(1-a.l)],ell.l,cap.h))
        self.r=r=I(np.repeat(rr[:-1],na),np.repeat(rr[1:],na))
        aa=np.linspace(0,1,na+1)
        alpha=I(np.tile(aa[:-1],len(rr)-1),np.tile(aa[1:],len(rr)-1))
        # Both affine interpolations agree on every physical point.
        vmin=(-r).mx((1-h*r.sq())/(2*a))
        v=vmin+(r-vmin)*alpha
        v2=r-(r-vmin)*(1-alpha)
        v=I(np.maximum(v.l,v2.l),np.minimum(v.h,v2.h))
        # Each individual nonnegative disk or phase loss fits into the entire budget.
        lower=(r-N*(s-x)).l
        upper=((N*(s-1+a*x)-r+1)/a).h
        self.v=v=I(np.maximum(v.l,lower),np.minimum(v.h,upper))
        keep=v.l<=v.h
        self.r=r=I(r.l[keep],r.h[keep]);self.v=v=I(v.l[keep],v.h[keep])
        self.delta=(r-v).pos()
        self.imag=((r+v).pos()*self.delta).sqrt().pos()
        self.logr=r.log()
        self.ineq=[];self.rhs=[]
        def le(arr,rhs):
            self.ineq.append(np.asarray(I(arr).l));self.rhs.append(float(I(rhs).h))
        def ge(arr,rhs):le(-I(arr),-I(rhs))
        def between(arr,rhs):le(arr,rhs);ge(arr,rhs)
        between(r,s);between(r.sq(),y);between(v,x)
        refl=(a.sq()+2*a*h*v+h.sq()*r.sq()).mx(1)
        ge(refl.log()/2,(1+N*h*(1-a*x/2)).log()/N)
        B=(n.sq()+(N*a).sq()-1)/(N*n*a)
        # Tight evaluation of the smaller root. The coefficient
        # 2/a + a - 2 suffers dependency for boxes near the boundary.
        deltaB=((1-a)*(n-N*a+1))/(n*a)
        # Numerator of B-2 equals (n-Na)^2-1=(N-Na)(n-Na+1).
        B=2+deltaB
        self.gamma=gamma=2/(B+(deltaB*(B+2)).sqrt())
        sc=1-a*gamma;shift=a*sc/(1+n*sc)
        num=(1-2*shift*v+shift.sq()*r.sq()).mx((1-shift*r).pos().sq()).mx(1.e-12)
        den=(gamma.sq()+2*gamma*sc*v+sc.sq()*r.sq()).mx(((1+gamma)/(1+a)).sq())
        self.logH=(num.log()-den.log())/2
        self.offset=(1+N*sc).log()
        le(self.logH,-self.offset/N)
        raw=(1-a*x)/(h*ell.sq())-1
        ge(self.logr,ell.log()+(n.log()+(1+N*raw.pos()).log()/2)/N)
        inv=1/r.sq();reInv=v*inv
        ge(2*a*reInv-inv,-N*h/n+var/((N-1)*cap.sq().sq()))
        ge(reInv,(N*a-(N-2))/n);le(reInv,(N*a+(N-2))/n)
        if peak is not None:ge((r.h>=peak.l).astype(float),1/N)
        # Integer counts strengthen the ordinary between-block variance bound.
        for k in (2,3,4,6,9,15,23):
            if k>N.l:continue
            kth=(s+((N-k)*var/k).sqrt()).mn(ell+N*(s-ell)/k)
            le((r.l>kth.h).astype(float),(k-1)/N)
        self.A=np.asarray(self.ineq)
        self.b=np.asarray(self.rhs)
        self.lp={}
        self.nrep=float((N.l+N.h)*.5)

    def proof_cost(self,vals,k,dual):
        y=np.maximum(0.,np.asarray(dual))
        if not np.isfinite(y).all():return np.inf
        # The outer LP coefficients are exact dyadics once the enclosing
        # scalar endpoints have been selected. Enclose each dual operation.
        pc=I(0);lev=I(0)
        for i,yv in enumerate(y):
            if yv>0:
                pc=pc+I(yv)*self.b[i]
                lev=lev+I(yv)*self.A[i]
        first=np.max((I(vals)-lev).h)
        second=np.max((-lev).h)
        return float((self.N*(pc+first)+k*(I(second)-first)).h)

    def infeasible(self):
        m=len(self.r.l);num=len(self.b)
        mat=np.column_stack([self.A,-np.maximum(1,abs(self.b))])
        res=linprog(np.r_[np.zeros(m),1.],A_ub=mat,b_ub=self.b,A_eq=[np.r_[np.ones(m),0]],b_eq=[1.],bounds=(0,None),method='highs')
        return bool(res.success and res.fun>1.e-10 and self.proof_cost(np.zeros(m),0,-res.ineqlin.marginals)<0)

    def upper_total(self,vals,k):
        vals=np.asarray(vals);m=len(vals)
        if k not in self.lp:
            if k==0:
                mat=self.A
                E=np.ones((1,m));f=[1]
            else:
                mat=np.hstack((self.A,self.A))
                one=np.ones(m);zero=0*one
                E=np.vstack((np.r_[one,zero],np.r_[zero,one]));f=[1-k/self.nrep,k/self.nrep]
            self.lp[k]=dict(A_ub=mat,b_ub=self.b,A_eq=E,b_eq=f,bounds=(0,None),method='highs')
        c=vals if not k else np.r_[vals,np.zeros(m)]
        res=linprog(-c,**self.lp[k])
        if not res.success:return self.proof_cost(vals,k,np.zeros(len(self.b)))
        return self.proof_cost(vals,k,-res.ineqlin.marginals)

    def separated(self,peak,realQ,panels=18,angleparts=6):
        """Distinguish one maximal Q and enclose the centered rest identity."""
        N,a,s,y,x=self.N,self.a,self.s,self.y,self.x
        M=N-1;n=N+1;ell=1/(1+a);h=1-a.sq()
        rho=(N*s-peak)/M
        second=(N*y-peak.sq())/M
        v=(N*x-realQ)/M
        v=I(max(v.l,((1-rho)/a).l,((1-h*second)/(2*a)).l),min(v.h,rho.h))
        if v.l>v.h or rho.h<ell.l or second.h<rho.sq().l:return True,{'method':'peak domain'}
        var=(second-rho.sq()).pos()
        cap2=peak.mn(rho+((M-1)*var).sqrt()).mn(M*rho-(M-1)*ell)
        qr=getattr(self,'rp',self.r);vr=getattr(self,'vp',self.v)
        pm=(qr.h>=peak.l)&(qr.l<=peak.h)&(vr.h>=realQ.l)&(vr.l<=realQ.h)
        rm=qr.l<=cap2.h
        if not np.any(pm) or not np.any(rm):return True,{'method':'peak cells'}
        # Three groups: retained rest, deleted rest, and the designated largest entry.
        def groups(k):
            groups=[(rm,M-k)]
            if k:groups.append((rm,I(k)))
            return groups+[(pm,I(1))]
        models={}
        def getmodel(k,feas=False):
            key=k,feas
            if key in models:return models[key]
            grp=groups(k)
            aa=np.hstack([self.A[:,mask] for mask,_ in grp])
            sizes=[int(np.count_nonzero(mask)) for mask,_ in grp]
            stops=np.cumsum([0]+sizes);E=np.zeros((len(grp),stops[-1]))
            for i in range(len(grp)):E[i,stops[i]:stops[i+1]]=1
            fp=[(float(num.l)+float(num.h))/(2*self.nrep) for _,num in grp]
            if feas:
                aa=np.column_stack([aa,-np.maximum(1,np.abs(self.b))])
                E=np.column_stack([E,np.zeros(len(grp))])
            models[key]=dict(A_ub=aa,b_ub=self.b,A_eq=E,b_eq=fp,bounds=(0,None),method='highs')
            return models[key]
        def dual(vals,k,ys,include_peak=False):
            vdual=np.maximum(0,np.asarray(ys));lev=I(0);const=I(0)
            for j,z in enumerate(vdual):
                if z>0:
                    lev=lev+I(z)*self.A[j];const=const+I(z)*self.b[j]
            lev=I(np.broadcast_to(lev.l,qr.l.shape),np.broadcast_to(lev.h,qr.h.shape))
            result=N*const
            for j,(mask,num) in enumerate(groups(k)):
                profit=vals if j==0 or (include_peak and j==len(groups(k))-1) else 0
                result=result+num*np.max((I(profit)-lev).h[mask])
            return float(result.h)
        def top(vals,k,include_peak=False):
            parts=[]
            for j,(mask,num) in enumerate(groups(k)):
                gain=vals if j==0 or (include_peak and j==len(groups(k))-1) else np.zeros(len(vals))
                parts.append(gain[mask])
            res=linprog(-np.concatenate(parts),**getmodel(k))
            yy=-res.ineqlin.marginals if res.success else np.zeros(len(self.b))
            return dual(vals,k,yy,include_peak)
        mm=getmodel(0,True);slots=mm['A_eq'].shape[1]
        phase=linprog(np.r_[np.zeros(slots-1),1.],**mm)
        if phase.success and phase.fun>1.e-10 and dual(np.zeros(len(qr.l)),0,-phase.ineqlin.marginals)<0:
            return True,{'method':'peak moment'}
        ip=(peak.sq()-realQ.sq()).pos().sqrt()
        # Conjugation lets the designated critical reciprocal have nonnegative imaginary part.
        ip=I(max(0.,ip.l),ip.h)
        vi=(rho.sq()-v.sq()).pos().sqrt().h
        imagMu=(s.sq()-x.sq()).pos().sqrt().h
        nvi=(N*I(-imagMu,imagMu)-ip)/M
        viL=max(-vi,nvi.l);viU=min(vi,nvi.h)
        if viL>viU:return True,{'method':'peak phase'}
        absc=np.linspace(0,1,panels+1)**2
        G2=[]
        for j in range(panels):
            lg=self.log_factor(a*I(absc[j],absc[j+1]))
            G2.append(I(upper_exp(top(lg,2))))
        gEnd=I(upper_exp(top(self.log_factor(a),0)))
        pp=I(upper_exp(top(self.logr.h,0,True)))
        t=(var/(M-1)).pos().sqrt();low=rho-t;big=rho+(M-1)*t
        pr=I(upper_exp((M*rho.log()).h))
        if low.l>0:pr=pr.mn(upper_exp((big.log()+(M-1)*low.log()).h))
        pp=pp.mn(peak*pr);gEnd=gEnd.mn(pr)
        edges=np.linspace(viL,viU,angleparts+1);worst=0.
        for vl,vh in zip(edges[:-1],edges[1:]):
            im=I(vl,vh)
            V2=v.sq()+im.sq()
            V2=I(max(0.,V2.l),min(V2.h,rho.sq().h,second.h))
            if V2.l>V2.h:continue
            dre=n*v-realQ;dim=n*im-ip
            DD=dre.sq()+dim.sq()
            dabs=DD.sqrt()
            dlow=max(dabs.l,(n*V2.sqrt()-peak).l)
            if dlow<=0:return False,{'method':'peak resonance'}
            # beta=N nu Q/(n nu-Q). For weight |1-t beta| use the
            # quotient numerator directly, plus an independent triangle upper.
            rr=N*(v*realQ-im*ip);ii=N*(v*ip+im*realQ)
            absb=N*V2.sqrt()*peak/dlow
            def weight(z):
                b1=1+z*absb
                b2=((dre-z*rr).sq()+(dim-z*ii).sq()).sqrt()/dlow
                w=b1.mn(b2)
                denreal=n*v-peak
                if denreal.l>0:
                    left=N*peak/n;right=N*v*peak/denreal
                    w=w.mn((1+z*left).mx(z*right-1))
                return w
            dw=(1-2*a*v+a.sq()*V2).pos().sqrt()
            cost=a*N*V2*pp/dlow+dw*weight(a)*gEnd
            integ=I(0)
            for j,env in enumerate(G2):
                xl=a*absc[j];xr=a*absc[j+1]
                w=weight(xl).mx(weight(xr))
                integ=integ+(xr.sq()-xl.sq())/2*w*env
            best=cost+M*(second-V2).pos()*integ
            worst=max(worst,float(best.h))
        return worst<1,{'method':'peak integral','upper':worst}

    def log_factor(self,u):
        vals=[]
        for end in (u.l,u.h):
            t=I(end)
            s1=1-2*t*self.v+t.sq()*self.r.sq()
            s2=(1-t*self.r).sq()+2*t*self.delta
            vals.append(np.minimum(s1.h,s2.h))
        total=np.maximum(vals[0],vals[1])
        return (I(np.maximum(total,2.**-90)).log()/2).h

    def contact(self,parts=24):
        """Exclude every possible contact of the right unit semicircle."""
        if self.infeasible():return True,{'method':'contact domain'}
        N,a,q,v=self.N,self.a,self.r,self.v
        # Original counterexamples may first be put in their minimum disk.
        # Varying the marked zero, with all other roots held fixed, yields
        # the target mean in the same minimum disk.
        realz=a-v/q.sq()
        imagz=self.imag/q.sq()
        h=1-a.sq()
        numerator=(h*q.sq()+2*a*v-1).pos()
        # Radial projection controls the pole uniformly even at c=1.
        # On the right semicircle |xi-eta|>=min(1,1-a+1/r).
        eta=a-1/q
        error=(2*self.delta/(q*q.sq())).sqrt()
        edges=1-(np.arange(parts,-1,-1,dtype=float)/parts)**2
        worst=-np.inf
        for l,r in zip(edges[:-1],edges[1:]):
            c=I(l,r);sn=(1-c.sq()).pos().sqrt().pos()
            # Either sign of the contact is possible. Reflecting the entire
            # configuration allows its imaginary part to be nonnegative.
            d2=(c-realz).sq()+(sn-imagz).sq()
            dref=(1-2*eta*c+eta.sq()).pos().sqrt()
            d2=d2.mx((dref-error).pos().sq())
            den1=1+2*(c-a)*v-2*sn*self.imag+(1+a.sq()-2*a*c)*q.sq()
            den1=den1.mx(d2*q.sq())
            if np.min(den1.l)<=0:return False,{'method':'contact pole','c':[float(l),float(r)]}
            kernel=(numerator/den1).h
            ub=self.upper_total(kernel,0)
            # Finite denominator throughout also excludes a multiple contact.
            required=N+2*h/((1-a).sq()+2*a*(1-c))
            margin=float((I(ub)-required).h)
            worst=max(worst,margin)
            if margin>=0:return False,{'method':'contact','c':[float(l),float(r)],'excess':margin}
        return True,{'method':'contact','excess':worst}

    def phase_integral(self,panels=24,parts=12):
        """Project the entire primitive onto a line, retaining the sign of the phase."""
        if self.infeasible():return True,{'method':'phase domain'}
        N,a,s,x=self.N,self.a,self.s,self.x
        ubP=I(upper_exp(min((N*s.log()).h,self.upper_total(self.logr.h,0))))
        vstep=((self.y-s.sq()).pos()/(N-1)).sqrt()
        if (s-vstep).l>0:
            ua=(s+(N-1)*vstep).log()+(N-1)*(s-vstep).log()
            ubP=ubP.mn(upper_exp(ua.h))
        # Classify the unavoidable rotation by the imaginary part of E q.
        # Complex conjugation of the full input permits this number to be nonnegative.
        max_im=min((s.sq()-x.sq()).pos().sqrt().h,self.upper_total(self.imag.h,0)/N.l)
        max_im=float(up(max(0.,max_im)))
        times=np.linspace(0,1,panels+1)**2
        infos=[]
        for j in range(panels):
            xx=a*I(times[j],times[j+1])
            anglo=angle_rectangle(I(xx.l)*self.imag,1-I(xx.l)*self.v)
            anghi=angle_rectangle(I(xx.h)*self.imag,1-I(xx.h)*self.v)
            ang=I(anglo.l,anghi.h)
            fmax=I(upper_exp(self.upper_total(self.log_factor(xx),0)))
            sqlo=((1-xx*self.r).sq()+2*xx*self.delta).mx((1-xx*self.v).sq()+(xx*self.imag).sq())
            if np.min(sqlo.l)>0:
                lower=self.upper_total((-I(sqlo.l).log()/2).h,0)
                fmin=I(lower_exp(-lower))
            else:fmin=I(0)
            # For every b the same angle is in -b*N*Im(mu) plus this symmetric error.
            center=float((xx.l+xx.h)*.5)
            guesses=[0.,center/(1+2*center),center,center/(1-.45*center),center/(1-.75*center)]
            errors=[]
            for b in guesses:
                er=I(b)*self.imag-ang
                cap=self.upper_total(np.maximum(-er.l,er.h),0)
                errors.append((b,cap))
            infos.append((I(times[j+1])-I(times[j]),fmin,fmax,errors))
        bins=np.linspace(0,max_im,parts+1);worst=np.inf
        for l,h in zip(bins[:-1],bins[1:]):
            mi=I(l,h);phases=[]
            for _,_,_,errors in infos:
                low=-np.inf;high=np.inf
                for b,err in errors:
                    val=-I(b)*N*mi+I(-err,err)
                    low=max(low,val.l); high=min(high,val.h)
                phases.append(I(low,high))
            best=-np.inf
            for theta in np.linspace(-np.pi,np.pi,33):
                score=I(0)
                for (dt,fl,fu,_),arg in zip(infos,phases):
                    c=cos_lower(arg-theta)
                    score=score+dt*(fl if c>=0 else fu)*c
                best=max(best,float(((N+1)*score-ubP).l))
            worst=min(worst,best)
        return worst>0,{'method':'primitive phase','margin':worst,'max_im':max_im,'P':float(ubP.h)}

    def verify(self,panels=18):
        if self.x.l>self.s.h:return True,{'method':'mean'}
        if self.infeasible():return True,{'method':'domain'}
        N,a,s,y,x=self.N,self.a,self.s,self.y,self.x
        pLog=self.upper_total(self.logr.h,0)
        P=I(min((N*s.log()).h,pLog))
        P=I(upper_exp(P.h))
        vstep=((y-s.sq()).pos()/(N-1)).sqrt()
        small=s-vstep;large=s+(N-1)*vstep
        if small.l>0:
            prad=large.log()+(N-1)*small.log()
            P=P.mn(upper_exp(prad.h))
        lh=(self.offset+self.upper_total(self.logH.h,0)).h
        H=I(min(1.,upper_exp(min(0.,lh))))
        om=((self.gamma+H)/(1+self.gamma*H)).mn(1)
        e0=np.linspace(0,1,panels+1)**2
        F=[];W=[];V=[]
        for j in range(panels):
            lo,hi=e0[j],e0[j+1]
            lg=self.log_factor(a*I(lo,hi))
            F.append(I(upper_exp(self.upper_total(lg,0))))
            W.append(I(upper_exp(self.upper_total(lg,1))))
            V.append(I(upper_exp(self.upper_total(lg,2))))
        weights=[(I(e0[j+1]).sq()-I(e0[j]).sq())/2 for j in range(panels)]
        Wsum=sum(w*b for w,b in zip(weights,W))
        fend=I(upper_exp(self.upper_total(self.log_factor(a),0))).mn(P)
        first=(fend+a*N*s*P*om/(N+1)+a.sq()*N*y*Wsum).h
        if first<1:return True,{'method':'first','upper':float(first)}
        cum=[I(0)]
        for w,prod in zip(weights,V):cum.append(cum[-1]+w*prod)
        tail=[I(0)]*(panels+1)
        for j in range(panels-1,-1,-1):tail[j]=tail[j+1]+(I(e0[j+1])-I(e0[j]))*F[j]
        caps=[F[0]]
        for j in range(1,panels):caps.append(F[j-1].mn(F[j]))
        caps.append(fend)
        mass_edges=np.linspace(max(0.,float(x.l)),float(s.h),11)
        best=0.
        for low,high in zip(mass_edges[:-1],mass_edges[1:]):
            m=I(low,high);values=[]
            for j in range(1,panels+1):
                at=a*e0[j]
                coeff=(1-2*at*x+(at*m).sq()).pos().sqrt()
                b=a*m*P*om+coeff*caps[j]+(N+1)*a*m*tail[j]+N*a.sq()*(y-m.sq()).pos()*cum[j]
                values.append(float(b.h))
            best=max(best,min(values))
        return best<1,{'method':'center','upper':best,'first':float(first),'P':float(P.h)}


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('degree',type=int);p.add_argument('a',type=float);p.add_argument('s',type=float)
    p.add_argument('Y',type=float);p.add_argument('x',type=float)
    p.add_argument('--grid',type=int,default=32);p.add_argument('--angles',type=int,default=9);p.add_argument('--panels',type=int,default=18)
    opts=p.parse_args()
    B=lambda v:decimal_box(v,v)
    print(Outer(opts.degree,B(opts.a),B(opts.s),B(opts.Y),B(opts.x),opts.grid,opts.angles).verify(opts.panels),flush=True)
