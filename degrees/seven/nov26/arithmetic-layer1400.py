"""Fixed scalar table for the inner bridge in certificate B, with decimal input and outward interval arithmetic."""
from fractions import Fraction as F
from decimal import Decimal
from mpmath import iv

iv.dps=45

def v(x):
    if hasattr(x, 'a'):
        return x
    if isinstance(x,F):
        return iv.mpf(x.numerator)/x.denominator
    return iv.mpf(str(x))

def lo(*xs):
    xs=list(map(v,xs))
    return iv.mpf([min(x.a for x in xs),min(x.b for x in xs)])

def hi(*xs):
    xs=list(map(v,xs))
    return iv.mpf([max(x.a for x in xs),max(x.b for x in xs)])

def places(s):
    return F(Decimal(s))

def gaussian(x):
    # Integral of exp(-t²/2) from zero to x for 0<=x<.7.
    assert x.a>=0 and x.b<v('.85')
    term=x
    out=term
    for j in range(1,16):
        term=-term*x*x*(2*j-1)/(2*j*(2*j+1))
        out+=term
    return out+iv.mpf([0,(-term*x*x*31/(32*33)).b])

rows=[
('.1','.11','1.27','.462','.67','0 .3 .7 .8'),('.11','.125','1.28','.461','.67','0 .4 .7 .8'),
('.125','.15','1.32','.456','.67','0 .4 .7 .8'),('.15','.2','1.41','.446','.67','0 .4 .7 .8'),
('.2','.275','1.59','.427','.61','.1 .5 .7 .8'),('.275','.35','1.79','.409','.53','0 .5 .8 .85'),
('.35','.4','1.99','.359','.52','0 .6 .8 .85'),('.4','.45','2.22','.325','.51','0 .6 .8 .8'),
('.45','.475','2.32','.303','.48','0 .7 .8 .8'),('.475','.49','2.34','.295','.43','0 .7 .8 .8'),
('.49','.5','2.45','.262','.45','0 .7 .8 .8')]
E=iv.exp;L=iv.ln;rt=iv.sqrt

def calc(row,N=2000,step=F(1,100),older=False,merged=False):
    als,aus,ks,tstart,ds,et=row
    al,au,K,t0,d=map(v,(als,aus,ks,tstart,ds))
    theta=au*K/(K-1);Q=lambda a:(K-1)/((1+a)*(K*(1+a)-1))
    V=8*L(1+N*(1-au))/9; H=lambda t:t*(1-t)/(2*(1+(K-1)*t)**2)
    rad=lambda t:((K-1)*t-L(1+(K-1)*t))/(K-1)**2
    k=lo(2*rad(t0)/t0**2,(1-t0)/(t0*(1+(K-1)*t0)**2))
    c=d/rt(k);X=al*rt(N*Q(al));assert (t0*X).a>c.b
    assert ((K-1)**2/(2*K-1)).a>=(au**2).b
    z=d/(1+k*theta**2)
    termInf=d*(2*gaussian(d)-rt(iv.pi/2))+2*E(-d**2/2)-1
    termLocal=d*gaussian(z)+E(-z**2/2)-1+k*theta**2*E(-z**2/2)
    first=hi(termInf,termLocal)/k
    if older:
        c=rt(iv.pi/(2*k))/2
        ws=list(map(v, ('0','.25','.5','.75','.90','1')))
        ii=[v(1)]+[2*iv.atan2(rt(w/(2-w)),v(1))/rt(w*(2-w)) for w in ws[1:]]
        sl=[(1+y)/(2-w) for w,y in zip(ws,ii)]
        ic=[w*(y-p) for w,y,p in zip(ws,ii,sl)]
        choices=[v(0),v(1)]+[(ic[i]-ic[i+1])/(sl[i+1]-sl[i]) for i in range(5)]
        first=hi(*(theta**2+(1/k-theta**2)*w-hi(*(a+b*w for a,b in zip(ic,sl)))/(4*k) for w in choices))
    ell=1/(1+au);bfrac=(K-1)/(K-ell)
    U=(K**2+K*ell+ell**2)/(K+ell);W=K**2*ell**2/(K+ell)
    q=hi(1,3*W*bfrac/U);M=lo(K,(U*q-W*bfrac)/q**v('1.5'))
    cubic=M*rt(iv.pi/2)/(rt(v(N))*k**v('1.5'))+2*K*M/(N*(1-au*K*t0)*k**2)
    if merged:
        q3=hi(Q(au),3*W*bfrac/U);M3=lo(K/rt(Q(au)),(U*q3-W*bfrac)/q3**v('1.5'))
        q4=hi(Q(au),2*W*bfrac/U);M4=lo(K**2/Q(au),K*(U*q4-W*bfrac)/q4**2)
        A=M3/rt(N*k);B=M4/(N*k*(1-au*K*t0))
        assert (k*theta**2).b<1
        first=hi(termInf+A*rt(iv.pi/2)+2*B,termLocal+A*d**3/3+B*d**4/4)/k
        cubic=v(0)
    late=0
    nodes=[places(tstart)]
    while nodes[-1]<F(95,100):
        nodes.append(min(F(95,100),nodes[-1]+step))
    nodes.append(F(1))
    for uu,ww in zip(nodes,nodes[1:]):
        u,w=v(uu),v(ww);r=rad(u);h=lo(H(u),H(w));h0=lo(r,h)
        eta=hi(0,1-h/r)
        if ww==1:
            eta=1-H(u)/r
            slope=u/(2*K*K)
            mass=E(-eta*V*u**2)*(1-E(-slope*1500*au**2*K*(1-u)))/slope
        else:
            a2=lo(1500*au**2*K,hi(N*al**2,1/h0))
            mass=(w*w-u*u)*a2*E(-h0*a2-eta*V*u*u)/2
        crit=lo(w,hi(u,1/(K+1)))
        deletion=E((1-ell)*w+(au*K)**2*lo(rad(w),H(crit)))*(1+c*K/rt(N*Q(au)))
        if merged:
            sub=c/(au*rt(1500*K)*w)
            deletion=E((1-ell)*w+(au*K)**2*lo(rad(w),H(crit)))*(1+c*K/rt(N*Q(au))-sub)
        else:sub=v(0)
        if (au*K*w).b<1:
            deletion=lo(deletion,1/(1-au*K*w)-sub)
        if ww!=1:
            theta1=au**2*(2*K-1)/(K-1)**2
            loss=L(K+1/(4*K))
            gs=lo(2*h0/(1-al**2),(1-eta)*(1-theta1)*rad(u)*(K-1)**2/loss)
            mass*=E(-gs*hi(0,9*V/8-loss))
        late+=mass*deletion
    tgrid=[t0]+[v(F(i,40)) for i in range(1,41) if F(i,40)>places(tstart)]
    tail=0
    for u,w in zip(tgrid,tgrid[1:]):
        eta=lo(v(".8"),hi(0,2*(w-v(".4"))))
        j=(u/w)**2
        C=(1-j)*j**(j/(1-j))
        Y=lo((1-eta)*rad(u)*X**2+eta*(V-v('.5'))*u**2,
        *(X**2*s*(1-s)/(2*(1+(K-1)*w)**2)+eta*(V-v('.5'))*s*s for s in (u,w)))
        tail+=theta**2*C*E(-Y)/(1-eta)
    if older:
        eta=v(et.split()[0]);ms=[(1-eta)*rad(t0)*X**2+eta*(V-v('.5'))*t0**2]
        for u,w in [(t0,v('.6')),(v('.6'),v(1))]:
            ms.extend(X**2*s*(1-s)/(2*(1+(K-1)*w)**2)+eta*(V-v('.5'))*s*s for s in (u,w))
        tail=theta**2*E(-lo(*ms))/(1-eta)
    dec=places(aus)
    P=v('.05' if dec<=F(1,5) else '.01' if dec<=F(475,1000) else '.005')
    if merged and places(als)>=F(475,1000):
        P=v('.0001')
    end=P*(au+c*au*rt(K)/rt(v(N)))+(lo(P,E(-V)) if merged else E(-V))
    return first,cubic,late,tail,end

if __name__=='__main__':
    from math import ceil
    for row in rows:
        terms=calc(row)
        # One final round upward to four decimal places, avoiding binary display rounding:
        out=[ceil(float(u.b)*10000+1e-9)/10000 for u in terms]
        assert sum(out)<1
        print(row[0],row[1],*out)
