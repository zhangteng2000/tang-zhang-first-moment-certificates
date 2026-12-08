"""Directed joint moment certificates for source zeros and derivative zeros.

Rows use the real parts and sums invariant under complex conjugation. This
does not assume that either empirical measure has conjugate symmetry.
"""
from outer_verify import Outer, I, np, linprog, decimal_box


def face(x,y,co,si,cut):
    v=co*x-cut;w=si*y
    return ((v+w).pos()+(v-w).pos())/2


class Joint(Outer):
    def __init__(self,N,a,s,y,x,ng=36,na=9,peak=None,imag_mean=None,directions=3):
        super().__init__(N,a,s,y,x,ng,na,peak)
        N,a,s,y,x=self.N,self.a,self.s,self.y,self.x
        n=N+1;h=1-a.sq();ell=1/(1+a)
        imag_mu_max=(s.sq()-x.sq()).pos().sqrt().h
        im=I(0,imag_mu_max) if imag_mean is None else I(imag_mean)
        # For |d|>max |q| each factor on 0<=t<=1 has a monotone
        # argument with total variation at most asin(|q|/|d|).
        # Their total must reach pi for an integral to vanish.
        qmax=float(np.max(self.r.h))
        dmax=(N*s/2).mx(qmax)
        dr=np.unique(np.clip(np.r_[np.geomspace(ell.l,dmax.h,ng+15),np.linspace(ell.l,dmax.h,ng//2),1.,1./(1.-a.l),qmax],ell.l,dmax.h))
        rr=I(np.repeat(dr[:-1],na),np.repeat(dr[1:],na))
        ab=np.linspace(0,1,na+1)
        al=I(np.tile(ab[:-1],len(dr)-1),np.tile(ab[1:],len(dr)-1))
        vm=(-rr).mx((1-h*rr.sq())/(2*a))
        v1=vm+(rr-vm)*al;v2=rr-(rr-vm)*(1-al)
        vv=I(np.maximum(v1.l,v2.l),np.minimum(v1.h,v2.h))
        self.gen=len(rr.l)
        boundary_r=I(dr[:-1],dr[1:])
        boundary_v=(1-h*boundary_r.sq())/(2*a)
        blo=np.maximum(boundary_v.l,-boundary_r.h);bhi=np.minimum(boundary_v.h,boundary_r.h)
        good=blo<=bhi
        rD=I(np.r_[rr.l,boundary_r.l[good]],np.r_[rr.h,boundary_r.h[good]])
        vD=I(np.r_[vv.l,blo[good]],np.r_[vv.h,bhi[good]])
        rr,vv=rD,vD
        wD=((rr-vv).pos()*(rr+vv).pos()).sqrt().pos()
        rQ=self.r;vQ=self.v;wQ=self.imag
        zd=a-vD/rD.sq();wd=wD/rD.sq()
        zq=a-vQ/rQ.sq();wq=wQ/rQ.sq()
        zd2=(1-2*a*vD+(a*rD).sq())/rD.sq()
        zq2=(1-2*a*vQ+(a*rQ).sq())/rQ.sq()
        # The polynomial disk condition also gives 0<=|z|^2<=1.
        zd2=zd2.mx(0).mn(1);zq2=zq2.mx(0).mn(1)
        self.rd,self.vd,self.wd=rD,vD,wD
        rowsQ=list(self.A);rowsD=[np.zeros(len(rD.l)) for _ in rowsQ];lim=list(self.b)
        def le(q,d,b):
            rowsQ.append(np.broadcast_to(I(q).l,rQ.l.shape))
            rowsD.append(np.broadcast_to(I(d).l,rD.l.shape))
            lim.append(float(I(b).h))
        def eq(q,d,b):
            le(q,d,b);le(-I(q),-I(d),-I(b))
        eq(-vQ,2*vD,0)
        # Two units of the source counting measure can be assigned to
        # circumcircle contacts with barycentre zero. The rest has mass N-2.
        # A counterexample can be normalized to both s=the tested mean and
        # circumradius one by moving only the interior marked zero to zero.
        contact=np.zeros(len(rD.l));contact[self.gen:]=1.
        eq(0,contact*zd,0)
        eq(n*vQ/rQ.sq(),-N*vD/rD.sq(),0)
        eq(-rQ.log(),rD.log(),-n.log()/N)
        eq(2*vQ.sq()-rQ.sq(),-3*(2*vD.sq()-rD.sq()),N*(x.sq()-im.sq())/4)
        le(-wQ,0,-im);le(0,-wD,-im/2)
        le(0,zd2,(N-2)/N+2/N)
        ct2=(1+a).sq()
        # Centre of the displacements 1/q. Its squared real part minus
        # imaginary part squared lies between -1 and (1+a)^2.
        eq((2*(vQ/rQ.sq()).sq()-1/rQ.sq()),-(1-2/n)*(2*(vD/rD.sq()).sq()-1/rD.sq()),I(-1,ct2.h)/N)
        for co,si in [(1.,0.),(0.,1.),(.75,.75),(-.75,.75)]:
            # Convexity of the positive-part trace for the Hermitian part
            # of the reciprocal matrix, averaged over opposite imaginary signs.
            le(face(vQ,wQ,co,si,0),-2*face(vD,wD,co,si,0),0)
            le(face(-vQ,wQ,co,si,0),-2*face(-vD,wD,co,si,0),0)
            for c in (-.75,-.3,0.,.35,.7,.9):
                le(face(zq,wq,co,si,c),-N/n*face(zd,wd,co,si,c),face(a,0,co,si,c)/n)
        # Majorization for squared moduli about the centroid.
        # Sum |zeta|^2 <= ((n-2)/n) sum_all |z|^2 + |centroid|^2.
        # Here the last square is at most 1 by the closed disk.
        le(zq2,-(n-2)/n*zd2,((n-2)/n*a.sq()+1)/N)
        # Necessary logarithmic inequalities from the exterior derivative.
        # The full complex average of (1-beta*z)^(-1) belongs to the
        # disk with centre M=1/(1-|beta|^2), radius M|beta|.
        test=[(t,0) for t in (-.985,-.9,-.65,-.3,.35,.7,.9,.977)]
        if directions:
            for t in (.72,.93,.985):
                for angle in np.linspace(.25,np.pi-.25,directions):
                    test.append((float(t*np.cos(angle)),float(t*np.sin(angle))))
        for br,bi in test:
            br,bi=I(br),I(bi);bs=br.sq()+bi.sq();B=bs.sqrt();M=1/(1-bs)
            l=1/(1+B);u=1/(1-B)
            slope=(u/l).log()/(u-l)
            def kernels(z,w,z2):
                v=1-br*z
                def single(sign):
                    top=v+sign*bi*w
                    den=(1-2*(1-top)+bs*z2).mx((1-B).sq())
                    # Rectangular enclosure with independent companion bound.
                    other=br*w+sign*bi*z
                    den=I(np.maximum(den.l,(top.sq()+other.sq()).l),np.minimum(den.h,(top.sq()+other.sq()).h))
                    return den.log()/2,top/den
                L1,G1=single(1);L2,G2=single(-1)
                return (L1+L2)/2,(G1+G2)/2
            Lq,_=kernels(zq,wq,zq2);Ld,Gd=kernels(zd,wd,zd2);La,Ga=kernels(a,I(0),a.sq())
            # (1/N)log |mean inv| = E Lq - E Ld - La/N.
            le(-Lq,Ld+slope*Gd/n,(-La-l.log()+slope*(l-Ga/n))/N)
            for anchor in (.65,1.,2.,5.):
                A=I(anchor)
                le(Lq,-Ld-M*Gd/(n*A),(La+(A.log()-1-M/A)/2+M*Ga/(n*A))/N)
        # All arrays have already been rounded outwards. Values below are
        # exact dyadic coefficients of the linear outer relaxation.
        self.A=np.asarray(rowsQ);self.D=np.asarray(rowsD);self.b=np.asarray(lim)
        self.lp={}

    def model(self,k,slack=False):
        key=k,slack
        if key in self.lp:return self.lp[key]
        blocks=[self.A]+([self.A] if k else [])+[self.D[:,:self.gen],self.D[:,self.gen:]]
        mat=np.hstack(blocks)
        sizes=[v.shape[1] for v in blocks]
        stops=np.cumsum([0]+sizes)
        E=np.zeros((len(sizes),stops[-1]))
        for i in range(len(sizes)):E[i,stops[i]:stops[i+1]]=1.
        f=[1-k/self.nrep]+([k/self.nrep] if k else [])+[1-2/self.nrep,2/self.nrep]
        if slack:
            mat=np.column_stack((mat,-np.maximum(1.,np.abs(self.b))))
            E=np.column_stack((E,np.zeros(len(sizes))))
        model=dict(A_ub=mat,b_ub=self.b,A_eq=E,b_eq=f,bounds=(0,None),method='highs')
        self.lp[key]=model
        return model

    def cost(self,values,k,dual):
        z=np.maximum(0.,np.asarray(dual))
        if not np.all(np.isfinite(z)):return np.inf
        pc=I(0);pQ=I(0);pD=I(0)
        for i in np.flatnonzero(z):
            yi=I(z[i]);pc=pc+yi*self.b[i];pQ=pQ+yi*self.A[i];pD=pD+yi*self.D[i]
        dlev=np.broadcast_to((-pD).h,self.rd.l.shape)
        g=float(np.max(dlev[:self.gen]));c=float(np.max(dlev[self.gen:]))
        q=float(np.max((I(values)-pQ).h));r=float(np.max((-pQ).h))
        return float((self.N*(pc+g+q)+2*(I(c)-g)+k*(I(r)-q)).h)

    def infeasible(self):
        model=self.model(0,True);slots=model['A_eq'].shape[1]
        res=linprog(np.r_[np.zeros(slots-1),1.],**model)
        return bool(res.success and res.fun>1.e-11 and self.cost(np.zeros(len(self.r.l)),0,-res.ineqlin.marginals)<0)

    def upper_total(self,values,k):
        c=np.r_[values,np.zeros(len(self.r.l)) if k else [],np.zeros(len(self.rd.l))]
        res=linprog(-c,**self.model(k))
        d=-res.ineqlin.marginals if res.success else np.zeros(len(self.b))
        return self.cost(values,k,d)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int);p.add_argument('a',type=float);p.add_argument('y',type=float);p.add_argument('x',type=float)
    p.add_argument('--s',type=float,default=1.);p.add_argument('--im',type=float,nargs=2);p.add_argument('--ng',type=int,default=32);p.add_argument('--na',type=int,default=8);p.add_argument('--verify',action='store_true')
    args=p.parse_args();b=lambda x:decimal_box(x,x)
    J=Joint(args.N,b(args.a),b(args.s),b(args.y),b(args.x),args.ng,args.na,imag_mean=decimal_box(*args.im) if args.im else None)
    print('empty',J.infeasible(),len(J.b),len(J.r.l),len(J.rd.l),flush=True)
    if args.verify:print(J.verify(18),flush=True)
