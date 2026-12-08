from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import ceil
im=run_path(str(Path(__file__).with_name('arithmetic-2000.py')))
v,E,L,lo,hi=(im[k] for k in ['v','E','L','lo','hi'])

def val(al,au,d,a0,b0,N=2000,ng=80):
    al,au,d,z0=map(v,(al,au,d,a0))
    K=v('1.9');rmax=v(6 if float(d.a)<=3 else 9 if float(d.b)<6 else 15)
    C=L(K+1/(4*K))/(K-1-L(K))
    L0=L(1+N*(1-au));V=8*L0/9;el=au/(1+au);g=(1+au)*K-1
    h=1+2*rmax*d/N
    m=-v('1.57')*d-g+lo(*((v('1.57')-v('7.37')*au**2)*u+hi(0,L0-C*u)/(1-al**2) for u in [v(0),d,lo(d,L0/C)]))
    j=lambda t:t*(1-t)/(1+v('.9')*t)**2
    if b0 is None:
        aa,bb=F(1,5),F(95,100)
        norm=v('.5')+lo(0,m)/z0
        sl=norm*j(v(aa))/v(aa)-el/z0
        assert sl.a>0
        s=1/(z0*sl**2)+E(el-V*v(bb)**2)/(norm*v(bb)/K**2)
    else:aa,bb=F(0),F(1);s=0
    for i in range(ng):
        a,b=(v(aa+(bb-aa)*F(x,ng)) for x in (i,i+1))
        j0=lo(j(a),j(b))
        if j0.a<=0:
            assert b0 is not None
            y=v(b0)
        else:
            y=hi(z0,2/j0)
            if b0 is not None:y=lo(v(b0),y)
        assert (y/2+m).a>0
        s+=y*E(el*b-(y/2+m)*j0)*(E(-V*a*a)-E(-V*b*b))/(2*V)
    return au+E(-V)+h*s

if __name__=='__main__':
    for al,au,d,ns in [('.1','.2','3',[20,35,65,120,None]),('.2','.3','5.30',[80,120,None]),('.3','.5','5.30',[180,None])]:
        out=[ceil(float(val(al,au,d,n,m).b)*10000+1e-9)/10000 for n,m in zip(ns,ns[1:])]
        assert max(out)<1
        print(al,au,*out)
