"""A scalar half-plane derivative obstruction retaining the common imaginary part."""
from math import comb
from outward import I,lower_exp


def power(v,n):
    acc=I(1)
    while n:
        if n&1:acc=acc*v
        n//=2
        if n:v=v.sq()
    return acc


def peak_caps(N,a,y,x,peak,K):
    R,D=peak;M=N-1;k=1+a;e=(1-x).pos();L=k*R-1;d=k*D
    r=1+(1-R)/M;er=(N*e-D)/M
    if er.h<0:return None
    er=er.pos();A=(N*a-L)/M
    if A.h<0:return None
    A=A.pos();mr=y+(y-R.sq())/M
    variance=(mr-r.sq())
    if variance.h<0:return None
    A2=A.sq()-k.sq()*variance.pos()/(M-1)
    if A2.h<0:return None
    A2=A2.pos();ratio=A
    if A.l>0:ratio=ratio.mn(A2/A)
    dr=k*er;wr=k*(er*(2*r-er)).pos().sqrt();W=k*(D*(2*R-D)).pos().sqrt()
    ur=A+(2*dr).pos().sqrt();Q=(L.sq()+2*k*D).pos().sqrt()
    ur2=k.sq()*mr-2*k*(r-er)+1
    um2=((M*ur.sq()-ur2)/(M-1)).pos();uratio=ur
    if (A-dr).l>0:uratio=uratio.mn(um2/(A-dr))
    rad=[I(1),A];mass=[I(1),ur];poserr=[I(0),I(0)];negerr=[I(0),dr];im=[I(0),wr]
    coef=I(1)
    for j in range(2,K+2):
        rad.append(A2 if j==2 else rad[-1]*ratio)
        mass.append(um2 if j==2 else mass[-1]*uratio)
        coef=coef*(1+(j-1)/(M-j+1))
        ap=power(A+dr+wr,j);am=power(A+dr-wr,j)
        loss=(coef*((ap+am)/2-power(A,j))).pos().mn(rad[j]+mass[j])
        poserr.append(loss);negerr.append(loss)
        im.append((coef*(ap-am)/2).pos().mn(mass[j]))
    out=[]
    for j in range(0,K+2):
        if not j:
            out.append((I(1),I(1),I(0),I(0),I(0)));continue
        q=j/N;rest=1-q
        abpeak=(L-d).pos()+(-(L-d)).pos()
        low=negerr[j-1] if (L-d).l>=0 else negerr[j-1].mx(poserr[j-1])
        hi=poserr[j-1] if (L-d).l>=0 else low
        re=rest*rad[j]+q*L*rad[j-1];ms=rest*mass[j]+q*Q*mass[j-1]
        up=rest*poserr[j]+q*(abpeak*hi+W*im[j-1])
        dn=rest*negerr[j]+q*(abpeak*low+d*rad[j-1]+W*im[j-1])
        ii=rest*im[j]+q*(abpeak*im[j-1]+W*(rad[j-1]+poserr[j-1].mx(negerr[j-1])).mn(mass[j-1]))
        out.append((re,ms,up,dn,ii))
    return out


def test(N,a,y,x,K=9,delta=None,imag=None,peak=None):
    N=I(N);a=I(a);x=I(x);y=I(y);n=N+1;M=N-1
    dt=1-a if delta is None else I(delta);b=dt/2
    if N.l<K or a.l<=0 or b.h*N.h>9:return False,{}
    k=1+a;e=(1-x).pos();d=k*e;w=k*(e*(2-e)).pos().sqrt()
    ratio=(1+1/N)*k.sq()/((1+a.sq())*(a+1/N))
    keep=(ratio.log()/(a*M)).pos().mn(1)
    A2=(a.sq()-k.sq()*(y-1)/M).mx(a.sq()*keep*(2-keep)).pos()
    T=(a+(2*d).sqrt()).pos();Tmin=(k*x-1).pos()
    B2=((N*T.sq()-(k.sq()*y-2*k*x+1))/(N-1)).pos()
    B=T
    if Tmin.l>0:B=B.mn(B2/Tmin)
    rad=[I(1),a,A2];mass=[I(1),T,B2];er=[I(0),d];ei=[I(0),w]
    plus=[I(0),I(0)];minus=[I(0),d]
    beta=I(0,w.h) if imag is None else k*I(imag)
    R=(1+((N-1)*(y-1).pos()).sqrt()).mn(1/k+N*(1-1/k))
    V2=(2*k.sq()*R*e).mn(k.sq()*y)
    if beta.sq().l>V2.h:return True,{'method':'half-plane imaginary range'}
    signed2=(N*(-2*a*d+d.sq()-beta.sq())-2*d+I(2*beta.sq().l,2*V2.h))/(N-1)
    for j in range(2,K+2):
        if j>=3:
            rad.append(rad[-1]*A2/a);mass.append(mass[-1]*B)
        higher=I(0);lower=I(0);im=I(0)
        mult=I(1)
        for m in range(j-1,-1,-1):
            mult=mult*(1+m/(N-m))
            for u in range(j-m+1):
                v=j-m-u
                weight=comb(j,m)*comb(j-m,u)*mult*rad[m]*power(d,v)
                bound=weight*power(w,u)
                if u%2:im=im+bound;continue
                sign=(-1)**(v+u//2)
                if u==0:
                    if sign>0:higher=higher+bound
                    else:lower=lower+bound
                elif u==2:
                    # After fixing the other distinct indices, the sum
                    # over ordered W_j W_k is at least -sum W_j^2.
                    neg=bound.mn(weight*V2/N)
                    if sign<0:higher=higher+neg;lower=lower+bound
                    else:higher=higher+bound;lower=lower+neg
                else:higher=higher+bound;lower=lower+bound
        if j==2:higher=higher.mn(signed2.pos());lower=lower.mn((-signed2).pos())
        plus.append(higher);minus.append(lower)
        er.append(higher.mx(lower).mn(rad[j]+mass[j]));ei.append(im.mn(mass[j]))
    if peak is not None:
        ext=peak_caps(N,a,y,x,peak,K)
        if ext is None:return True,{'method':'half-plane reserved atom'}
        for j in range(1,K+2):
            ra,ma,up,down,ii=ext[j]
            rad[j]=rad[j].mn(ra);mass[j]=mass[j].mn(ma)
            plus[j]=plus[j].mn(up);minus[j]=minus[j].mn(down);ei[j]=ei[j].mn(ii)
    def weights(m):
        # E t=(m+1)/(m+2) for the probability density (m+1)t^m.
        jj=I(lower_exp(((N-m)*(1-b*(I(m+1)/(m+2))).log()).l))
        wts={};coef=I(1)
        for j in range(m+1,K+2):
            coef=coef*(N-j+1)*b/(j-m)
            wts[j]=coef*(I(m+1)/(j+1))/jj
        # Geometric overestimate beyond K, using consecutive binomial ratios.
        rr=(N-K-1)*b*B/(K+2-m)
        if rr.h>=1:return None,None
        tail=wts[K+1]*mass[K+1]/(1-rr)
        return wts,tail
    old=None;best=-float('inf');order=0
    for m in range(0,min(K-1,6)+1):
        coeff,tail=weights(m)
        if coeff is None:return False,{'method':'half-plane tail'}
        if m==0:val=I(1)
        elif m==1:val=dt+d
        elif m==2:val=dt+d+A2-minus[2]
        else:
            val=dt+d+A2*(1-A2/a)
            for j in range(2,m+1):val=val-(minus[j] if j%2==0 else plus[j])
        for j in range(m+1,K+1):
            loss=minus[j] if m%2==0 else rad[j]+plus[j]
            if m==0 and j==1:loss=I(0) if (a-d).l>=0 else d
            loss=loss.mn(mass[j])
            val=val-coeff[j]*loss
        val=val-tail
        if old is not None:
            prev,powercoeff,ptail=old
            imag=(1+powercoeff[m])*ei[m]+ptail+tail
            for j in range(m+1,K+1):imag=imag+(powercoeff[j]+coeff[j])*ei[j]
            score=(I(val.l)*I(prev.l)-imag.sq()/4).l if val.l>0 and prev.l>0 else -float('inf')
            if score>best:best=float(score);order=m-1
            if score>0:return True,{'method':'half-plane radial derivatives','order':m-1,'margin':float(score)}
        old=val,coeff,tail
    return False,{'method':'half-plane radial derivatives','order':order,'margin':best}


def sweep(N,a,y,x,parts=8,angles=4,K=8):
    import numpy as np
    N,a,y,x=map(I,(N,a,y,x));k=1+a;ell=1/k
    low=1+(y-1)/(1-ell);high=(1+((N-1)*(y-1).pos()).sqrt()).mn(ell+N*(1-ell))
    if low.l>high.h:return True,{'method':'half-plane peak support'}
    edge=np.linspace(low.l,high.h,parts+1);worst=float('inf');h=1-a.sq()
    for l,r in zip(edge[:-1],edge[1:]):
        R=I(l,r);cap=(N*(1-x)).mn(2*R).mn((R-(1-h*R.sq())/(2*a)).pos())
        de=np.linspace(0,max(0.,float(cap.h)),angles+1)
        for dl,dh in zip(de[:-1],de[1:]):
            good,info=test(N,a,y,x,K,peak=[R,I(dl,dh)])
            if not good:return False,dict(method='half-plane peak',peak=[float(l),float(r),float(dl),float(dh)],detail=info)
            worst=min(worst,info.get('margin',float('inf')))
    return True,{'method':'half-plane peak','margin':worst}


if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser()
    for key in ('N','a','Y','x'):p.add_argument(key,type=float)
    p.add_argument('--sweep',action='store_true');o=p.parse_args()
    print((sweep if o.sweep else test)(o.N,I(o.a),I(o.Y),I(o.x)))
