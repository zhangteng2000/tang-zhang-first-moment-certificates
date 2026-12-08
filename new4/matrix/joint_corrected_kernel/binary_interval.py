"""Independent outward NumPy intervals with directed MPFR transcendental bounds.

Every arithmetic operation is rounded once toward each infinity after NumPy's
binary64 operation. Square root is an IEEE basic operation. A library root
estimate is accepted only after independently directed integer-power tests;
uncertified estimates fall back to MPFR. Log/exp are evaluated with directed
113-bit MPFR and outward binary64 conversion. No numerical quadrature library
is used.
"""
import numpy as np
import gmpy2 as gp

def down(x):return np.nextafter(np.asarray(x,dtype=float),-np.inf)
def up(x):return np.nextafter(np.asarray(x,dtype=float),np.inf)

def _power_bound(values,n,upper):
    values=np.asarray(values,dtype=float)
    result=np.ones_like(values);base=values
    rounding=up if upper else lambda z:np.maximum(0,down(z))
    with np.errstate(over='ignore',under='ignore',invalid='raise'):
        while n:
            if n&1:result=rounding(result*base)
            n//=2
            if n:base=rounding(base*base)
    return result

def _root_bound(values,n,upper):
    values=np.asarray(values,dtype=float)
    shape=values.shape;flat=values.ravel()
    if n==1:return values.copy()
    result=np.empty_like(flat)
    zero=flat==0;infinite=np.isposinf(flat)
    result[zero]=0;result[infinite]=np.inf
    active=np.flatnonzero(~(zero|infinite))
    target=flat[active]
    with np.errstate(all='ignore'):
        guesses=np.power(target,1./n)
    valid=np.isfinite(guesses)&(guesses>0)
    unresolved=np.arange(len(active))
    for _ in range(24):
        if not len(unresolved):break
        indices=unresolved[valid[unresolved]]
        if len(indices):
            powers=_power_bound(guesses[indices],n,not upper)
            passed=powers>=target[indices] if upper else powers<=target[indices]
            solved=indices[passed]
            result[active[solved]]=guesses[solved]
            keep=np.ones(len(active),dtype=bool);keep[solved]=False
            unresolved=unresolved[keep[unresolved]]
        if len(unresolved):
            guesses[unresolved]=np.nextafter(guesses[unresolved],np.inf if upper else -np.inf)
            valid[unresolved]=np.isfinite(guesses[unresolved])&(guesses[unresolved]>0)
    if len(unresolved):
        rounding=gp.RoundUp if upper else gp.RoundDown
        with gp.context(gp.get_context(),precision=113,round=rounding):
            for index in unresolved:
                value=float(gp.rootn(gp.mpfr(float(target[index])),n))
                result[active[index]]=float(up(value) if upper else np.maximum(0,down(value)))
    return result.reshape(shape)

def _transcendental(values,function,upper,nonnegative=False):
    values=np.asarray(values,dtype=float)
    rounding=gp.RoundUp if upper else gp.RoundDown
    with gp.context(gp.get_context(),precision=113,round=rounding):
        result=np.fromiter((float(function(gp.mpfr(float(value))))
                            for value in values.ravel()),float,count=values.size)
    result=up(result) if upper else down(result)
    if nonnegative:result=np.maximum(0,result)
    return result.reshape(values.shape)

class I:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        self.l=np.asarray(l,dtype=float);self.h=np.asarray(l if h is None else h,dtype=float)
        if np.any(self.l>self.h):raise ValueError('reversed interval')
    def __add__(self,z):
        z=asI(z);return I(down(self.l+z.l),up(self.h+z.h))
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,z):return self+-asI(z)
    def __rsub__(self,z):return asI(z)+-self
    def __mul__(self,z):
        z=asI(z);p=np.broadcast_arrays(self.l*z.l,self.l*z.h,self.h*z.l,self.h*z.h)
        return I(down(np.minimum.reduce(p)),up(np.maximum.reduce(p)))
    __rmul__=__mul__
    def __truediv__(self,z):
        z=asI(z)
        if np.any((z.l<=0)&(z.h>=0)):raise ZeroDivisionError('interval contains zero')
        return self*I(down(1/z.h),up(1/z.l))
    def __rtruediv__(self,z):return asI(z)/self
    def sq(self):
        lower=np.minimum(self.l*self.l,self.h*self.h)
        lower=np.where((self.l<=0)&(self.h>=0),0,down(lower))
        return I(lower,up(np.maximum(self.l*self.l,self.h*self.h)))
    def positive(self):return I(np.maximum(0,self.l),np.maximum(0,self.h))
    def sqrt(self):
        if np.any(self.h<0):raise ValueError('negative square root')
        return I(np.maximum(0,down(np.sqrt(np.maximum(0,self.l)))),up(np.sqrt(np.maximum(0,self.h))))
    def __pow__(self,n):
        if n<0:return 1/(self**(-n))
        z=I(1);b=self
        while n:
            if n&1:z=z*b
            n//=2
            if n:b=b*b
        return z
    def power_counts(self,counts):
        if np.any(self.l<0):raise ValueError('nonnegative base required')
        counts=np.asarray(counts,dtype=np.int64)
        shape=np.broadcast_shapes(self.l.shape,counts.shape)
        z=I(np.ones(shape));b=self
        while np.any(counts):
            mask=(counts&1)!=0;zz=z*b
            z=I(np.where(mask,zz.l,z.l),np.where(mask,zz.h,z.h))
            counts=counts//2
            if np.any(counts):b=b*b
        return z
    def root(self,n):
        if np.any(self.l<0):raise ValueError('nonnegative root required')
        if n<1:raise ValueError('positive root order required')
        return I(_root_bound(self.l,n,False),_root_bound(self.h,n,True))
    def log(self):
        if np.any(self.l<=0):raise ValueError('positive logarithm argument required')
        return I(_transcendental(self.l,gp.log,False),_transcendental(self.h,gp.log,True))
    def log1p(self):
        if np.any(self.l<=-1):raise ValueError('log1p argument must exceed -1')
        return I(_transcendental(self.l,gp.log1p,False),_transcendental(self.h,gp.log1p,True))
    def exp(self):
        return I(_transcendental(self.l,gp.exp,False,True),_transcendental(self.h,gp.exp,True,True))
    def sum(self,axis):
        # Explicit binary-tree addition: every individual addition is rounded
        # outward, without relying on NumPy's unspecified reduction order.
        left,right=np.broadcast_arrays(self.l,self.h)
        ll=np.moveaxis(left,axis,0);hh=np.moveaxis(right,axis,0)
        if not len(ll):return I(np.zeros(ll.shape[1:]))
        while len(ll)>1:
            paired=2*(len(ll)//2)
            low=down(ll[:paired:2]+ll[1:paired:2])
            high=up(hh[:paired:2]+hh[1:paired:2])
            if paired<len(ll):
                low=np.concatenate((low,ll[-1:]),axis=0)
                high=np.concatenate((high,hh[-1:]),axis=0)
            ll,hh=low,high
        return I(ll[0],hh[0])
    def prod(self,axis):
        ll=np.moveaxis(self.l,axis,0);hh=np.moveaxis(self.h,axis,0)
        out=I(np.ones(np.broadcast_shapes(ll.shape[1:],hh.shape[1:])))
        for l,h in zip(ll,hh):out=out*I(l,h)
        return out

def asI(x):return x if isinstance(x,I) else I(x)
def imin(*xs):
    xs=[asI(x) for x in xs]
    return I(np.minimum.reduce(np.broadcast_arrays(*(x.l for x in xs))),np.minimum.reduce(np.broadcast_arrays(*(x.h for x in xs))))
def imax(*xs):
    xs=[asI(x) for x in xs]
    return I(np.maximum.reduce(np.broadcast_arrays(*(x.l for x in xs))),np.maximum.reduce(np.broadcast_arrays(*(x.h for x in xs))))
