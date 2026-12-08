"""Closed-box research checker for direct weighted radial Minkowski.

Scope: exact-first-moment MEC-normalized polynomial configurations, with the
marked root a real and interior and the unmarked roots' MEC the unit disk.

This is independent of the frozen angular-disabled replay.  All finite radial
candidates are retained whenever their feasibility is uncertain.  Time panels
use concave determinant-root tangents and convex quadratic endpoint maxima.
"""
import json,math,sys,time,hashlib
from pathlib import Path
import numpy as np
from binary_interval import I,imin,imax,down,up

def concentration(N):
    if N>=120:return I(32)/25
    if N>=34:return I(5)/4
    if N>=12:return I(6)/5
    if N>=9:return I(23)/20
    return I(11)/10

def reflected_gap(N,a,s,x):
    s=I(s.h);x=I(x.h);h=1-a.sq()
    d=a.sq()+2*a*h*x+h.sq()*s;L=1+N*h*(1-a*x/2)
    da=2*a+2*x*(1-3*a.sq())-4*a*h*s
    La=N*(-2*a+(3*a.sq()-1)*x/2)
    sign=N*da*L-2*d*La
    if sign.h<0:a=I(a.l)
    elif sign.l>0:a=I(a.h)
    h=1-a.sq();d=a.sq()+2*a*h*x+h.sq()*s;L=1+N*h*(1-a*x/2)
    return d**N-L.sq()

def contract(N,box):
    al,ah,sl,sh,xl,xh=map(float,box)
    if not (0<al<=ah<1 and N>=6):raise ValueError('unsupported physical root')
    sl=max(sl,1.);xl=max(xl,0.);xh=min(xh,1.)
    if sl>sh or xl>xh:return None,'range'
    a=I(al,ah);s=I(sl,sh);x=I(xl,xh);h=1-a.sq()
    # This upper bound increases with a on the present a>1/3,N>=6 range.
    if N*al>1+2/N:
        sh=min(sh,float(((N*I(ah).sq()+1+I(2)/N)/(1+I(ah)).sq()).h))
    xh=min(xh,float((I(sh)/concentration(N)).sqrt().h))
    if sl>sh or xl>xh:return None,'second moment/concentration'
    s=I(sl,sh);x=I(xl,xh)
    if reflected_gap(N,a,s,x).h<0:return None,'reflection'
    if reflected_gap(N,a,s,I(xl)).h<0:
        left,right=xl,xh
        for _ in range(10):
            mid=(left+right)/2
            if reflected_gap(N,a,s,I(mid)).h<0:left=mid
            else:right=mid
        xl=left
    return [al,ah,sl,sh,xl,xh],''

def profiles(N,a,s):
    v=s-1
    # Relax the moving support to its proved box-wide lower endpoint.  The
    # moment extremum theorem is valid for this larger fixed support set.
    ell_box=1/(1+a);ell=I(ell_box.l);d=1-ell
    U=1+((N-1)*v).sqrt();L=1-(v/(N-1)).sqrt()
    if L.l<=0:raise ValueError('canonical support not positive')
    rr=[[U,L,I(1)]];kk=[[1,N-1,0]]
    jmax=min(N-2,int((N*v/(v+d.sq())).h))
    for j in range(jmax+1):
        m=N-j;b=1+I(j)/m*d
        vv=I(N)/m*v-I(N*j)/(m*m)*d.sq()
        if vv.h<0:continue
        vv=vv.positive()
        for low,high,kl,kh in ((b-(vv/(m-1)).sqrt(),b+((m-1)*vv).sqrt(),m-1,1),
                               (b-((m-1)*vv).sqrt(),b+(vv/(m-1)).sqrt(),1,m-1)):
            if low.h<ell.l or high.h<ell.l or low.l>U.h or high.l>U.h:continue
            low=I(max(float(low.l),float(ell.l)),min(float(low.h),float(U.h)))
            high=I(max(float(high.l),float(ell.l)),min(float(high.h),float(U.h)))
            rr.append([ell,low,high]);kk.append([j,kl,kh])
    return I(np.array([[float(z.l) for z in row] for row in rr])[:,:,None],
             np.array([[float(z.h) for z in row] for row in rr])[:,:,None]),np.array(kk)[:,:,None],ell

def upper(N,box,panels=32):
    a=I(*box[:2]);s=I(*box[2:4]);x=I(*box[4:6]);h=1-a.sq();m=N-1
    rr,kk,ell=profiles(N,a,s)
    # Binary exact squared grid: panels must be a power of two.
    if panels&(panels-1):raise ValueError('dyadic time mesh required')
    ends=np.arange(panels+1,dtype=float)**2/(panels*panels)
    tl=I(ends[:-1]);th=I(ends[1:]);tm=I((ends[:-1]+ends[1:])/2)
    hm=(float(h.l)+float(h.h))/2
    # This is a chosen binary64 tangent point, not an enclosure operation.
    theta=I(hm*tm.l)
    r2=rr.sq();c=1+theta*r2
    repeats=np.maximum(0,kk-1)
    pp=c.power_counts(repeats).prod(1)
    slope=(I(repeats)*r2/c).sum(1)
    poly_l=[];poly_h=[];der_l=[];der_h=[]
    for row in range(len(kk)):
        counts=kk[row,:,0];active=np.flatnonzero(counts)
        rs=[I(float(r2.l[row,i,0]),float(r2.h[row,i,0])) for i in active]
        if len(active)==2:
            T=rs[0]*rs[1]/s;D=I(0)
        else:
            T=I(0)
            for ii in range(3):
                for jj in range(ii+1,3):T=T+int(counts[ii]+counts[jj])*rs[ii]*rs[jj]/(N*s)
            D=rs[0]*rs[1]*rs[2]/s
            if list(counts)==[N-2,1,1]:
                # The two interior values are b +/- sqrt(v).  Express their
                # symmetric quantities without introducing square-root width.
                e=I(float(rr.l[row,0,0]),float(rr.h[row,0,0]))
                b0=(N-(N-2)*e)/2
                vv=((N*s-(N-2)*e.sq())/2-b0.sq()).positive()
                pair=(b0.sq()-vv).sq()
                T=(2*(N-1)*e.sq()*(b0.sq()+vv)+2*pair)/(N*s)
                D=e.sq()*pair/s
        poly=1+theta*T+theta.sq()*D
        deriv=T+2*theta*D
        poly_l.append(poly.l);poly_h.append(poly.h);der_l.append(deriv.l);der_h.append(deriv.h)
    poly=I(np.asarray(poly_l),np.asarray(poly_h));deriv=I(np.asarray(der_l),np.asarray(der_h))
    g=(pp*poly).positive().root(m)
    gd=(g/m*(slope+deriv/poly)).positive()
    c0=g-theta*gd
    refl=1+N*h*(1-a*x/2)
    avg=a.sq()+2*a*h*x+h.sq()*s
    rb=imax(1,(refl.sq()/(s*avg)).positive().root(m))
    rb=I(rb.l)  # One common numerical lower bound for all h-corners.
    corners=[]
    for he in (I(h.l),I(h.h)):
        c1=gd*he-c0+(c0-rb)/he;c2=gd*(1-he)
        for te in (tl,th):corners.append((c0+c1*te+c2*te.sq()).h)
    bracket=np.maximum.reduce(corners).max(axis=0)
    # Every actual candidate has a nonnegative determinant-root bracket.
    bracket=np.maximum(0,bracket)
    bb=I(0,bracket)
    weighted=N*s*(bb**(m//2))*(bb.sqrt() if m%2 else 1)
    # Global H and product upper bounds decrease with the second moment.
    vlo=I(box[2]-1);U0=1+((N-1)*vlo).sqrt();L0=1-(vlo/(N-1)).sqrt()
    P=U0*(L0**m)
    H=(1+tl*(U0-1))*((1+tl*(L0-1))**m)
    rho=1+(s-1)/(1-ell)
    W=N*(1+(1-tl).sq()*(s-1)/((1+tl*(ell-1))*(1+tl*(rho-1))))
    physical=N*P*((1+a-a*tl)**m)
    # The actual quadratic is convex in time; each endpoint is enclosed.
    q1=1-2*a*x*tl+a.sq()*s*tl.sq();q2=1-2*a*x*th+a.sq()*s*th.sq()
    mq=I(0,np.maximum(q1.h,q2.h))*I(N)/m
    mean=N*s*(mq**(m//2))*(mq.sqrt() if m%2 else 1)
    kernel=imin(weighted,H*W,physical,mean)
    mu=imin(1,(s/concentration(N)).sqrt(),(2*x/a).positive().sqrt())
    contact=((1+2*a*N*x+a.sq()*N*N*mu.sq()).sqrt()+a*(N-2))/(N+1)*P
    meanend=(1-2*a*x+a.sq()*s).positive()
    fend=imin(P,meanend**(N//2)*(meanend.sqrt() if N%2 else 1))
    endpoint=imin(contact,fend+a*N*mu/(N+1)*P)
    weights=(th.sq()-tl.sq())/2
    integral=(kernel*weights).sum(0)
    rhs=endpoint+a.sq()*integral
    if not np.isfinite(rhs.h):raise ValueError('overflow')
    return float(rhs.h),len(kk),float(endpoint.h)

def prove(N,box,panels=32,max_nodes=100000):
    stack=[(list(map(float,box)),0)];accepted=[];rejected=[];trace=[];nodes=0;deep=0;worst=0.;start=time.time()
    scale=np.array([1.,1.,1.])
    while stack and nodes<max_nodes:
        raw,depth=stack.pop();nodes+=1;deep=max(deep,depth)
        cut,reason=contract(N,raw)
        if cut is None:
            accepted.append({'box':raw,'rule':reason});trace.append({'input':raw,'depth':depth,'rule':reason});continue
        rhs,count,end=upper(N,cut,panels)
        if rhs<1:
            accepted.append({'box':raw,'contracted':cut,'rhs_upper':rhs.hex(),'profiles':count});worst=max(worst,rhs)
            trace.append({'input':raw,'depth':depth,'contracted':cut,'rule':'integral','rhs_upper':rhs.hex()})
        else:
            widths=np.array([cut[1]-cut[0],cut[3]-cut[2],cut[5]-cut[4]])/scale
            axis=int(np.argmax(widths));lo=2*axis;hi=lo+1;mid=(cut[lo]+cut[hi])/2
            if mid==cut[lo] or mid==cut[hi]:rejected.append({'box':raw,'rhs_upper':rhs.hex()});trace.append({'input':raw,'depth':depth,'rule':'unresolved','rhs_upper':rhs.hex()});continue
            left=cut.copy();right=cut.copy();left[hi]=mid;right[lo]=mid
            stack.extend([(right,depth+1),(left,depth+1)])
            trace.append({'input':raw,'depth':depth,'contracted':cut,'rule':'split','axis':axis,'midpoint':mid})
        if nodes%100==0:print(json.dumps({'nodes':nodes,'pending':len(stack),'accepted':len(accepted),'depth':deep,'worst':worst,'seconds':time.time()-start}),flush=True)
    return {'passed':not stack and not rejected,'N':N,'root':[float(z).hex() for z in box],
            'panels':panels,'nodes':nodes,'max_depth':deep,'worst_upper':worst.hex(),
            'accepted':accepted,'remaining':stack,'rejected':rejected,'trace':trace,'seconds':time.time()-start,
            'arithmetic':'outward binary64 basic operations and directed MPFR rootn',
            'scope':'independent research; not a dependency of the angular-disabled replay'}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--panels',type=int,default=32);p.add_argument('--max-nodes',type=int,default=100000);p.add_argument('--output',default='result.json');args=p.parse_args()
    root=[.9140625,.91796875,1.1753835458829194,11.17224566120936,.3253709346137587,1.]
    sources=(Path(__file__).name,'binary_interval.py')
    hashes={name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in sources}
    result=prove(50,root,args.panels,args.max_nodes)
    assert hashes=={name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in sources}
    result['source_hashes']=hashes
    result['source_record']='8cbb6bb11119881bd1f9e44df9a4eab73f8c8095f7c08a2c92f52d0c9077dc76'
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('accepted','remaining','rejected','trace')},indent=2),flush=True)
