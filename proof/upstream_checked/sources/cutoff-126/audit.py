"""Outward-rounded fixed-point arithmetic, built solely from Python integers."""
import ast
import builtins
import inspect
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
P=144
B=1<<P
def ceildiv(x,y): return -((-x)//y)
@lru_cache(maxsize=65536)
def fixed_endpoints(value):
    f=Fraction(str(value))*B
    return f.numerator//f.denominator,ceildiv(f.numerator,f.denominator)
class I:
    __slots__=('lo','hi')
    def __init__(self,x=0,y=None):
        if y is None:
            if isinstance(x,I): self.lo,self.hi=x.lo,x.hi
            elif isinstance(x,int):self.lo=self.hi=x*B
            else:self.lo,self.hi=fixed_endpoints(x)
        else:self.lo,self.hi=x,y
    def __add__(self,o):
        o=I(o);return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __abs__(self):
        if self.lo>=0:return self
        if self.hi<=0:return -self
        return I(0,max(-self.lo,self.hi))
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,o):return self+-I(o)
    def __rsub__(self,o):return I(o)+-self
    def __mul__(self,o):
        o=I(o);v=[a*b for a in [self.lo,self.hi] for b in [o.lo,o.hi]]
        return I(min(v)//B,ceildiv(max(v),B))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=I(o);assert o.lo*o.hi>0
        if o.hi<0:return (-self)/(-o)
        return self*I(B*B//o.hi,ceildiv(B*B,o.lo))
    def __rtruediv__(self,o):return I(o)/self
    def __pow__(self,n):
        if isinstance(n,I) and n==I(".5"): return sqrt(self)
        assert isinstance(n,int) and n>=0
        if n==0:return I(1)
        if n%2:return self*(self**(n-1))
        a=self**(n//2);l=0 if a.lo<=0<=a.hi else min(a.lo*a.lo,a.hi*a.hi)//B
        return I(l,ceildiv(max(a.lo*a.lo,a.hi*a.hi),B))
    def __rpow__(self,o):return I(o)**self
    def __lt__(self,o):return self.hi<I(o).lo
    def __le__(self,o):return self.hi<=I(o).lo
    def __gt__(self,o):return I(o)<self
    def __ge__(self,o):return I(o)<=self
    def __eq__(self,o):
        if o==math.inf if isinstance(o,float) else False:return False
        o=I(o);return self.lo==self.hi==o.lo==o.hi
    def __float__(self):return self.lo/B
def mn(*args):
    if len(args)==1:args=list(args[0])
    c=[I(x) for x in args];return I(min(x.lo for x in c),min(x.hi for x in c))
def mx(*args):
    if len(args)==1:args=list(args[0])
    c=[I(x) for x in args];return I(max(x.lo for x in c),max(x.hi for x in c))
def sqrt(x):
    x=I(x); assert x.lo>=0,(x.lo,x.hi)
    v=math.isqrt(x.hi*B);return I(math.isqrt(x.lo*B),v+(v*v<x.hi*B))
@lru_cache(maxsize=400000)
def ep(k):
    if k==0:return I(1)
    if k< -144*B:return I(0,1)
    if k<0:return I(1)/ep(-k)
    s=max(0,k.bit_length()-P+2);v=I(k,k)/(2**s)
    t=I(1);ans=t
    for j in range(1,32):
        t=t*v/j;ans+=t
    tail=t*v/32*2
    ans=I(ans.lo,(ans+tail).hi)
    for _ in range(s):ans=ans**2
    return ans
_coar=[I(1)]; _fine=[I(1)]
for table,step,n in [(_coar,ep(-B//64),9216),(_fine,ep(-B//16384),256)]:
    for _ in range(n):table.append(table[-1]*step)
@lru_cache(maxsize=300000)
def ef(k):
    if k==0:return I(1)
    if k>45*B:return ep(k)
    if k>0:return I(1)/ef(-k)
    if k< -144*B:return I(0,1)
    w=-k;i,w=divmod(w,B//64);j,w=divmod(w,B//16384)
    r=I(w,w); r2=r*r;v=1-r+r2/2-r2*r/6
    t=I(v.lo,(v+r2*r2/24).hi)
    return _coar[i]*_fine[j]*t
def exp(x):
    x=I(x);return I(ef(x.lo).lo,ef(x.hi).hi)
def expm1(x):return exp(x)-1
def logseries(y):
    z=(y-1)/(y+1);s=I(0);t=z
    for j in range(64):
        s+=t/(2*j+1);t*=z*z
    return I((s*2).lo,(2*(s+2*t/129)).hi)
LG2=logseries(I(2))
@lru_cache(maxsize=50000)
def lg(k):
    power=k.bit_length()-1-P
    y=I(k,k)/(2**power) if power>=0 else I(k,k)*(2**(-power))
    return logseries(y)+power*LG2
def log(x):
    x=I(x);assert x.lo>0
    return I(lg(x.lo).lo,lg(x.hi).hi)
def loadfn(path, kept, preset=None):
    src=Path(path).read_text();tree=ast.parse(src)
    tree.body=[n for n in tree.body if (isinstance(n,ast.FunctionDef) and n.name in kept) or (isinstance(n,ast.Assign) and all(isinstance(t,ast.Name) and t.id not in ['__name__'] for t in n.targets))]
    class Trans(ast.NodeTransformer):
        def visit_Constant(self,n):
            if not isinstance(n.value,float):return n
            return ast.copy_location(ast.Call(func=ast.Name(id='I',ctx=ast.Load()),args=[ast.Constant(ast.get_source_segment(src,n))],keywords=[]),n)
        def visit_BinOp(self,n):
            self.generic_visit(n)
            if isinstance(n.op,ast.Div):
                n.left=ast.Call(func=ast.Name(id='I',ctx=ast.Load()),args=[n.left],keywords=[])
            return n
    tree=ast.fix_missing_locations(Trans().visit(tree))
    ns={'I':I,'sqrt':sqrt,'log':log,'exp':exp,'expm1':expm1,'max':mx,'min':mn,'inf':math.inf};ns.update(preset or {});exec(compile(tree,path,'exec'),ns)
    return ns
