"""New finite-moment and joint quartic-correction bounds without radial-profile enumeration.

Scope: exact-first-moment MEC-normalized polynomial configurations, with the
marked root a real and interior and the unmarked roots' MEC the unit disk.

This is independent of the frozen angular-disabled replay.  A single exact finite-list fourth-moment lower extremizer supplies the
weighted radial bound. No radial profile is enumerated.  Time panels
use concave determinant-root tangents and convex quadratic endpoint maxima.
"""
import json,math,sys,time,hashlib
from pathlib import Path
import numpy as np
from binary_interval import I,imin,imax,down,up

CONCENTRATION_VERSION='v5'
CONCENTRATION_OVERRIDE={}

def set_concentration_version(version='v5',override=None):
    global CONCENTRATION_VERSION,CONCENTRATION_OVERRIDE
    if version not in ('v2','v3','v4','v5'):raise ValueError('unsupported concentration version')
    CONCENTRATION_VERSION=version
    CONCENTRATION_OVERRIDE={} if override is None else dict(override)

def concentration_fraction(N):
    from fractions import Fraction
    if N in CONCENTRATION_OVERRIDE:return Fraction(CONCENTRATION_OVERRIDE[N])
    if CONCENTRATION_VERSION in ('v4','v5'):
        if N>=120:return Fraction(33,25)
        if N>=48:return Fraction(13,10)
        if N>=30:return Fraction(32,25)
        if N>=20:return Fraction(5,4)
    if N>=120:return Fraction(32,25)
    if N>=34:return Fraction(5,4)
    if N>=12:return Fraction(6,5)
    if N>=9:return Fraction(23,20)
    return Fraction(11,10)

def concentration(N):
    value=concentration_fraction(N)
    return I(value.numerator)/value.denominator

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

def finite_variance_lower(N,ell_value,s_value):
    """One exact ceiling, then directed arithmetic for the fourth-moment minimum.

    Return a box-wide lower bound on Var(r^2). The bound is evaluated at
    the support and second-moment lower endpoints. Both monotonicities are
    proved in finite_lower_moment_theorem.tex and its box-bound addendum.
    """
    from fractions import Fraction as F
    e=F(float(ell_value));sv=F(float(s_value));S=N*(1-e)
    Q=N*(sv-2*e+e*e)
    if not (0<e<1 and 1<=sv and S*S/N<=Q<=S*S):
        raise ValueError('infeasible finite radial moments')
    ratio=S*S/Q
    count=(ratio.numerator+ratio.denominator-1)//ratio.denominator
    ell=I(float(ell_value));s=I(float(s_value));SS=N*(1-ell)
    if count==1:
        fourth=((N-1)*ell**4+(ell+SS)**4)/N
    else:
        QQ=N*(s-2*ell+ell.sq())
        vv=(QQ/count-(SS/count).sq()).positive()
        alpha=SS/count-((count-1)*vv).sqrt()
        beta=SS/count+(vv/(count-1)).sqrt()
        fourth=((N-count)*ell**4+(ell+alpha)**4+(count-1)*(ell+beta)**4)/N
    variance=(fourth-s.sq()).positive()
    return float(variance.l),count


def canonical_reflection_gap(N,a,s,x):
    """Directed upper bound for log(product maximum)-2log(reflection lower).

    The exact maximum is monotone in x. In its upper-cap branch it
    decreases with s whenever tau*B >= 2a(1-x); this condition also
    guarantees that the branch applies. Otherwise the general branch-free
    formula is enclosed directly.
    """
    x=I(x.h);h=1-a.sq();tau=((s-1)/(N-1)).positive().sqrt()
    aa=a+h*(1-tau);bb=a+h*(1+(N-1)*tau)
    if (tau*bb-2*a*(1-x)).l>=0:
        s=I(s.l);tau=((s-1)/(N-1)).positive().sqrt()
        aa=a+h*(1-tau);bb=a+h*(1+(N-1)*tau)
        tt=bb.sq()-2*N*a*h*(1-x)
        if tt.l>0:
            upper=2*(N-1)*aa.log()+tt.log()
            refl=1+N*h*(1-a*x/2)
            return upper-2*refl.log()
    d=a.sq()+2*a*h*x+h.sq()*s;U=aa.sq()
    if U.l<=0 or d.l<=0:return I(-np.inf,np.inf)
    capped=U+N*(d-U).positive()
    upper=imin(N*d.log(),(N-1)*U.log()+capped.log())
    refl=1+N*h*(1-a*x/2)
    return upper-2*refl.log()

def finite_reference(N,ell_value,s_value):
    from fractions import Fraction as F
    e=F(float(ell_value));sv=F(float(s_value));S=N*(1-e);Q=N*(sv-2*e+e*e)
    ratio=S*S/Q;count=(ratio.numerator+ratio.denominator-1)//ratio.denominator
    ell=I(float(ell_value));s=I(float(s_value));SS=N*(1-ell)
    if count==1:
        radii=I([float(ell.l),float((ell+SS).l)],[float(ell.h),float((ell+SS).h)])
        counts=np.array([N-1,1],dtype=np.int64)
    else:
        QQ=N*(s-2*ell+ell.sq());vv=(QQ/count-(SS/count).sq()).positive()
        alpha=ell+SS/count-((count-1)*vv).sqrt();beta=ell+SS/count+(vv/(count-1)).sqrt()
        radii=I([float(ell.l),float(alpha.l),float(beta.l)],[float(ell.h),float(alpha.h),float(beta.h)])
        counts=np.array([N-count,1,count-1],dtype=np.int64)
    fourth=(radii**4*counts).sum(0)/N
    return radii,counts,fourth

def corrected_G_box(N,ell_value,sl,sh,theta_values):
    """Rigorous quartic-correction box bound with an arbitrary numerical split.

    Floating bisection only chooses exact binary64 split points. Every
    accepted bound is then recomputed by directed arithmetic; no optimality
    or bisection decisions are trusted by the proof.
    """
    radii,counts,fourth=finite_reference(N,ell_value,sl)
    theta_values=np.asarray(theta_values,dtype=float)
    rv=(radii.l+radii.h)/2;yy=rv*rv;theta=theta_values
    approximate_fourth=float(counts@(yy*yy)/N)
    factor=1+yy[:,None]*theta
    logF=counts@np.log(factor);Sminus=(counts[:,None]*yy[:,None]/factor).sum(0)
    kl=theta*theta/648;ks=theta*27/2048;sigma=sh-sl
    left=np.full(theta.shape,max(0.,approximate_fourth-sl*sl))
    right=np.full(theta.shape,max(float(left.max()),(N-1)*(sh-ell_value*ell_value)**2))
    for _ in range(40):
        mid=(left+right)/2;delta=np.maximum(0.,mid+sl*sl-approximate_fourth)
        A0=Sminus+N*ks*delta+N*sigma
        c=6/(A0*theta)
        peak=(10*c+20)/(np.sqrt(9*c*c-8*c+144)+3*c-8)
        kj=theta*theta/6*(peak*peak+(c-2)*peak-c-3)/(1+peak)**4
        logB=logF+np.log(A0)-1+Sminus/A0+N*kj*delta+N*(theta+1/A0)*sigma-np.log(N*sl)
        spread=np.sqrt(mid/(N-1));low=sh-spread;high=sh+(N-1)*spread
        logC=(N-2)*np.log1p(theta*low)+np.log1p(theta*low*high/sh)
        below=logB<logC;left=np.where(below,mid,left);right=np.where(below,right,mid)
    split=(left+right)/2
    delta_choice=np.maximum(0.,split+sl*sl-approximate_fourth)
    a0_values=Sminus+N*ks*delta_choice+N*sigma
    if np.any(a0_values<=0) or np.any(theta_values<=0):raise ValueError('positive search parameters required')
    # Everything after this point is an outward enclosure of the theorem.
    th=I(theta_values);rr=I(radii.l[:,None],radii.h[:,None]);kk=counts[:,None]
    factors=1+th*rr.sq();Fminus=factors.power_counts(kk).prod(0)
    Sminus=(rr.sq()*kk/factors).sum(0)
    delta=(I(split)+I(sl).sq()-fourth).positive();sigma=I(sh)-I(sl)
    a0=I(a0_values);c=6/(a0*th)
    peak=(10*c+20)/((9*c.sq()-8*c+144).sqrt()+3*c-8)
    kj=(th.sq()/6*(peak.sq()+(c-2)*peak-c-3)/(1+peak)**4).positive()
    B=Fminus*(a0.log()-1+Sminus/a0+N*kj*delta+N*(th+1/a0)*sigma).exp()/(N*I(sl))
    spread=(I(split)/(N-1)).sqrt();low=I(sh)-spread;high=I(sh)+(N-1)*spread
    if np.any(low.l<=0):raise ValueError('invalid numerical variance split')
    C=(1+th*low)**(N-2)*(1+th*low*high/I(sh))
    return imax(B,C).positive().root(N-1)

def upper(N,box,panels=32):
    a=I(*box[:2]);s=I(*box[2:4]);x=I(*box[4:6]);h=1-a.sq();m=N-1
    # Binary exact squared grid: panels must be a power of two.
    if panels<=0 or panels>32768 or panels&(panels-1):raise ValueError('supported dyadic time mesh required')
    ends=np.arange(panels+1,dtype=float)**2/(panels*panels)
    tl=I(ends[:-1]);th=I(ends[1:]);tm=I((ends[:-1]+ends[1:])/2)
    ell=I((1/(1+a)).l)
    vlo=I(box[2])-1;U0=1+((N-1)*vlo).sqrt();L0=1-(vlo/(N-1)).sqrt()
    P=U0*(L0**m)
    H=(1+tl*(U0-1))*((1+tl*(L0-1))**m)
    rho=1+(s-1)/(1-ell)
    W=N*(1+(1-tl).sq()*(s-1)/((1+tl*(ell-1))*(1+tl*(rho-1))))
    physical=N*P*((1+a-a*tl)**m)
    q1=1-2*a*x*tl+a.sq()*s*tl.sq();q2=1-2*a*x*th+a.sq()*s*th.sq()
    mq=I(0,np.maximum(q1.h,q2.h))*I(N)/m
    mean=N*s*(mq**(m//2))*(mq.sqrt() if m%2 else 1)
    baseline=imin(H*W,physical,mean)
    mu=imin(1,(s/concentration(N)).sqrt(),(2*x/a).positive().sqrt())
    contact=((1+2*a*N*x+a.sq()*N*N*mu.sq()).sqrt()+a*(N-2))/(N+1)*P
    meanend=(1-2*a*x+a.sq()*s).positive()
    fend=imin(P,meanend**(N//2)*(meanend.sqrt() if N%2 else 1))
    endpoint=imin(contact,fend+a*N*mu/(N+1)*P)
    weights=(th.sq()-tl.sq())/2
    simple_rhs=endpoint+a.sq()*(baseline*weights).sum(0)
    if simple_rhs.h<1:return float(simple_rhs.h),0,float(endpoint.h)
    variance_lower,positive_count=finite_variance_lower(N,float(ell.l),float(s.l))
    # The exact finite lower variance increases in both ell and s. The
    # canonical squared-radius upper expression increases in s and
    # decreases in its spread t. These scalar choices cover the whole box.
    spread=I(float((I(variance_lower)/(N-1)).sqrt().l))
    upper_s=I(float(s.h));low=upper_s-spread;high=upper_s+(N-1)*spread
    if low.l<=0:raise ValueError('nonpositive canonical lower entry')
    pair=low*high/upper_s
    hm=(float(h.l)+float(h.h))/2
    theta=I((hm*tm.l)[None,:])
    first=1+theta*low;second=1+theta*pair
    g=(first**(N-2)*second).positive().root(m)
    gd=(g/m*((N-2)*low/first+pair/second)).positive()
    c0=g-theta*gd
    refl=1+N*h*(1-a*x/2)
    avg=a.sq()+2*a*h*x+h.sq()*s
    rb=imax(1,(refl.sq()/(s*avg)).positive().root(m))
    # Harmonic lower bound uses the exact moving ell(a), not the relaxed
    # common endpoint used to enumerate radial candidates.
    exact_ell=1/(1+a);delta=1-exact_ell;v=s-1;z=v+delta.sq()
    log_ref=imax(2*refl.log(),2*N*delta.sq()/z*(h*z/delta).log1p()-2*a*h*N*(1-x))
    vh=I(s.h)-1
    third_over_s=(1+3*vh+I(N-2)/I(N-1).sqrt()*vh*vh.sqrt())/(1+vh)
    harmonic=((log_ref-2*(a+h*third_over_s).log())/m).exp()
    rb=imax(rb,harmonic)
    M=imin(N*a/(1+a),1+(m*v).sqrt())
    vcap=(a+h*M).sq()
    rb=imax(rb,(refl.sq()/vcap).positive().root(m),
            (refl.sq()*s/(s+M.sq()*(avg-1).positive())).positive().root(m))
    # Version 5 retains both independently proved scalar inequalities. The
    # second coefficient is certified in root/sharper_joint_scalar.tex.
    joint_coefficients=[(9,8)]
    if CONCENTRATION_VERSION=='v5':joint_coefficients.append((43,40))
    for numerator,denominator in joint_coefficients:
        coefficient=I(numerator)/denominator
        C=I(numerator)/(denominator*h.sq());B=((1+a).sq()-coefficient)/h.sq()
        A=s-C*(avg-1);bmean=1/avg;S0=A-B*(2*refl.log()/N)
        joint=None
        if (B*avg).h<=N:joint=refl.sq()/s*imax(bmean,S0)
        elif B.l>0 and S0.l>bmean.h:
            joint=imin(refl.sq()*S0,bmean*(N*(A-bmean)/B).exp())/s
        if joint is not None:rb=imax(rb,joint.positive().root(m))
    rb=I(rb.l)  # One common numerical lower bound for all h-corners.
    corners=[]
    for he in (I(h.l),I(h.h)):
        c1=gd*he-c0+(c0-rb)/he;c2=gd*(1-he)
        for te in (tl,th):corners.append((c0+c1*te+c2*te.sq()).h)
    bracket=np.maximum.reduce(corners).max(axis=0)
    old_bb=I(0,np.maximum(0,bracket))
    old_weighted=N*s*(old_bb**(m//2))*(old_bb.sqrt() if m%2 else 1)
    old_rhs=endpoint+a.sq()*(imin(old_weighted,baseline)*weights).sum(0)
    if old_rhs.h<1:return float(old_rhs.h),positive_count,float(endpoint.h)
    # Strong variance continuation plus a second-order midpoint panel rule.
    theta_mid=up(float(h.h)*tm.h)
    corr=corrected_G_box(N,float(ell.l),float(s.l),float(s.h),theta_mid)
    midpoint_corners=[]
    for he in (I(h.l),I(h.h)):
        midpoint_corners.append((corr+tm*((corr-rb)/he-corr)).h)
    bmid=I(0,np.maximum(0,np.maximum.reduce(midpoint_corners)))
    theta_hi=I(up(float(h.h)*th.h))
    ghi=((1+theta_hi*low)**(N-2)*(1+theta_hi*pair)).positive().root(m)
    glower=1+I(h.l)*tl*ell.sq()
    gv=I(np.maximum(1,glower.l),ghi.h)
    gp=I(float(ell.sq().l),float(s.h));tv=I(tl.l,th.h)
    derivative=((1-h)*gv-rb)/h+(h+(1-h)*tv)*gp
    D=I(0,np.maximum(np.abs(derivative.l),np.abs(derivative.h)))
    K=2*(1-I(h.l))*I(s.h);p=I(m)/2
    local_peak=bmid+D*(th-tl)/2
    bmax=I(0,np.maximum(0,np.minimum(bracket,local_peak.h)))
    power1=bmax**((m-2)//2)*(bmax.sqrt() if m%2 else 1)
    power2=bmax**((m-4)//2)*(bmax.sqrt() if m%2 else 1)
    second=N*s*(2*p*power1*D+th*(p*(p-1)*power2*D.sq()+p*power1*K))
    dt=th-tl
    mid_power=bmid**(m//2)*(bmid.sqrt() if m%2 else 1)
    midpoint_panel=dt*tm*N*s*mid_power+dt**3/24*second
    integral=imin(midpoint_panel,baseline*weights,old_weighted*weights).sum(0)
    rhs=endpoint+a.sq()*integral
    if not np.isfinite(rhs.h):raise ValueError('overflow')
    return float(rhs.h),positive_count,float(endpoint.h)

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
