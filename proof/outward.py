"""Outward IEEE binary64 intervals and an interval logarithm for finite operands."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'proof_deps'))
import gmpy2 as gp

dn=lambda x: np.nextafter(x,-np.inf)
up=lambda x: np.nextafter(x,np.inf)

class I:
    __array_priority__=1000
    def __init__(self,l,h=None):
        if isinstance(l,I):
            self.l,self.h=l.l,l.h
        else:
            self.l=np.asarray(l,dtype='float64');self.h=self.l if h is None else np.asarray(h,dtype='float64')
    def __add__(self,o):
        o=I(o);return I(dn(self.l+o.l),up(self.h+o.h))
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,o):return self+(-I(o))
    def __rsub__(self,o):return I(o)+(-self)
    def __mul__(self,o):
        o=I(o)
        a,b,c,d=self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h
        return I(dn(np.minimum(np.minimum(a,b),np.minimum(c,d))),up(np.maximum(np.maximum(a,b),np.maximum(c,d))))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=I(o)
        if np.any((o.l<=0)&(o.h>=0)):raise ArithmeticError('interval divisor includes zero')
        return self*I(dn(1/o.h),up(1/o.l))
    def __rtruediv__(self,o):return I(o)/self
    def sq(self):
        return I(np.where((self.l<=0)&(self.h>=0),0,dn(np.minimum(self.l*self.l,self.h*self.h))),up(np.maximum(self.l*self.l,self.h*self.h)))
    def sqrt(self):return I(dn(np.sqrt(np.maximum(0,self.l))),up(np.sqrt(np.maximum(0,self.h))))
    def pos(self):return I(np.maximum(0,self.l),np.maximum(0,self.h))
    def mx(self,o):
        o=I(o);return I(np.maximum(self.l,o.l),np.maximum(self.h,o.h))
    def mn(self,o):
        o=I(o);return I(np.minimum(self.l,o.l),np.minimum(self.h,o.h))
    def log(self):
        return I(_logpoint(self.l).l,_logpoint(self.h).h)


with gp.context(precision=53,round=gp.RoundDown):
    _ln2lo=float(gp.log(gp.mpfr(2)))
with gp.context(precision=53,round=gp.RoundUp):
    _ln2hi=float(gp.log(gp.mpfr(2)))
_ln2=I(_ln2lo,_ln2hi)

def _logpoint(x):
    if np.any(x<=0) or not np.isfinite(x).all():
        raise ArithmeticError('logarithm needs a positive finite endpoint')
    m,k=np.frexp(x);m=I(m*2);k=k-1
    w=(m-1)/(m+1);w2=w.sq()
    term=w;total=w
    # On 1 <= m < 2, |w|<=1/3. The tail after degree 23 is at most
    # 2*(1/3)^25/(25*(1-1/9)) < 2^-42.
    for degree in range(3,24,2):
        term=term*w2;total=total+term/degree
    return 2*total+I(k)*_ln2+I(0,2.**-42)

def upper_exp(value):
    with gp.context(precision=53,round=gp.RoundUp):
        return float(gp.exp(gp.mpfr(float(value))))

def lower_exp(value):
    with gp.context(precision=53,round=gp.RoundDown):
        return float(gp.exp(gp.mpfr(float(value))))

with gp.context(precision=53,round=gp.RoundDown):_pilo=float(gp.const_pi())
with gp.context(precision=53,round=gp.RoundUp):_pihi=float(gp.const_pi())
pi=I(_pilo,_pihi)

def angle_rectangle(y,x):
    """Range of atan2(y,x) with y>=0, taking values from zero to pi."""
    y=I(y);x=I(x)
    yl=np.maximum(0,y.l);yh=np.maximum(0,y.h)
    nums=np.where(x.h>=0,yl,yh)
    dens=np.broadcast_to(x.h,nums.shape)
    with gp.context(precision=53,round=gp.RoundDown):
        lo=np.array([float(gp.atan2(gp.mpfr(float(v)),gp.mpfr(float(u)))) if v!=0 or u!=0 else 0. for v,u in zip(nums,dens)])
    nums=np.where(x.l>=0,yh,yl)
    dens=np.broadcast_to(x.l,nums.shape)
    with gp.context(precision=53,round=gp.RoundUp):
        hi=np.array([float(gp.atan2(gp.mpfr(float(v)),gp.mpfr(float(u)))) if v!=0 or u!=0 else _pihi for v,u in zip(nums,dens)])
    zero=(x.l<=0)&(x.h>=0)&(yl==0)
    return I(np.where(zero,0,lo),np.where(zero,_pihi,hi))

def cos_lower(arg):
    arg=I(arg)
    if arg.h-arg.l>6.29:return -1.
    kk=int(np.floor(float(arg.l)/(2*_pihi)))
    for k in range(kk-2,kk+4):
        cut=(2*k+1)*pi
        if cut.h>=arg.l and cut.l<=arg.h:return -1.
    with gp.context(precision=53,round=gp.RoundDown):
        return min(float(gp.cos(gp.mpfr(float(arg.l)))),float(gp.cos(gp.mpfr(float(arg.h)))))

def decimal_box(lo,hi):
    return I(dn(float(lo)),up(float(hi)))
