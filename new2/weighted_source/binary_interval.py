"""Outward IEEE binary64 intervals; directed MPFR is used for integer roots.

Every arithmetic operation is rounded once toward each infinity after NumPy's
binary64 operation.  Square root is an IEEE basic operation.  No library power,
logarithm, exponential or numerical quadrature is used.
"""
import numpy as np
import gmpy2 as gp

def down(x):return np.nextafter(np.asarray(x,dtype=float),-np.inf)
def up(x):return np.nextafter(np.asarray(x,dtype=float),np.inf)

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
        shape=np.broadcast_shapes(self.l.shape,self.h.shape)
        left=np.broadcast_to(self.l,shape).ravel();right=np.broadcast_to(self.h,shape).ravel()
        with gp.context(gp.get_context(),precision=53,round=gp.RoundDown):
            lo=np.fromiter((float(gp.rootn(gp.mpfr(float(x)),n)) for x in left),float,count=len(left))
        with gp.context(gp.get_context(),precision=53,round=gp.RoundUp):
            hi=np.fromiter((float(gp.rootn(gp.mpfr(float(x)),n)) for x in right),float,count=len(right))
        return I(lo.reshape(shape),hi.reshape(shape))
    def sum(self,axis):
        # Sequential additions are explicitly rounded; np.sum is not assumed
        # to have any particular summation tree.
        ll=np.moveaxis(self.l,axis,0);hh=np.moveaxis(self.h,axis,0)
        out=I(np.zeros(np.broadcast_shapes(ll.shape[1:],hh.shape[1:])))
        for l,h in zip(ll,hh):out=out+I(l,h)
        return out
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
