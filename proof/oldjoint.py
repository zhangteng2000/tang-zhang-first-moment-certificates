"""Couple a trace/occupancy enclosure to the normalized radial middle comparison."""
import argparse,ctypes,hashlib,json,os
from pathlib import Path
from time import monotonic
import numpy as np
from outward import I
from fast_tag import root,point,early
from sharp_native import enclose
from interval_roots import native_roots,partition

def library(name):
    return ctypes.CDLL(str(root/'baseline'/name))

middle=library(os.environ.get('TZ_MIDDLE_LIBRARY','midtrace.dll')).tz_middle
middle.argtypes=[ctypes.c_int]*2+[ctypes.c_double]*11+[ctypes.c_int]*3+[point]
middle.restype=ctypes.c_int
parameters=library(os.environ.get('TZ_TAG_LIBRARY','tag_moments.dll')).tz_parameters
parameters.argtypes=[point,ctypes.c_int,ctypes.c_int,point];parameters.restype=ctypes.c_int

def test(n,m,a,y,x,s,grid,angles,panels,depth,budget,max_a=.94000000001,method='middle',sub=8):
    N=I(n,m);x=enclose(N,a,y,x,s)
    if x.l>x.h:return True,'trace',x,0
    if a.h<.3333999998 or y.h<1.0499999999999:return True,'prior endpoint',x,0
    yes,why=early(N,a,s,y,x,60)
    if yes:return True,'radial cancellation',x,0
    az=a*s;yn=y/s.sq();xn=x/s
    if az.l<.2 or az.h>max_a or yn.l<1.:return False,'outside integration range',x,0
    pp=np.asarray([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    out=np.array([0.,1.,1.,0.,1.,float(xn.l),float(xn.h)],dtype=float)
    if grid:
        code=parameters(pp,grid,angles,out)
        if code==1:return True,'joint moment domain',x,0
        if code<0:out=np.array([0.,1.,1.,0.,1.,float(xn.l),float(xn.h)])
    lo=max(xn.l,out[5]);hi=min(xn.h,out[6])
    xn=I(lo,hi)
    if lo>hi:return True,'joint moment trace',x,0
    x=I(max(x.l,(s*xn).l),min(x.h,(s*xn).h))
    z=np.zeros(1);common=(n,m,float(az.l),float(az.h),float(yn.l),float(yn.h),float(lo),float(hi),*out[:5])
    tried=0
    if method in ('middle','both') and az.h<=.94000000001:
        ok=middle(*common,panels,depth,budget,z);tried+=max(0,int(z[0]))
        if ok==1:return True,'middle integral',x,tried
    if method in ('angular','both'):
        if not hasattr(test,'angular'):
            lib=library(os.environ.get('TZ_ANGULAR_LIBRARY','angulartrace.dll'));test.angular_module=lib
            test.angular=lib.tz_angular;test.angular.argtypes=[ctypes.c_int]*2+[ctypes.c_double]*11+[ctypes.c_int]*4+[point]
            test.angular.restype=ctypes.c_int
        ok=test.angular(*common,panels,sub,depth,budget,z);tried+=max(0,int(z[0]))
        if ok==1:return True,'angular integral',x,tried
    return False,'open',x,tried

def run(raw,band,box,s,opt):
    if len(box)==4:
        n,m=band;l,h,yl,yh=box;xl,xh=-float(s.h),float(s.h)
    else:n,m,l,h,yl,yh,xl,xh=box[:8]
    a=I(l,h);y=I(yl,yh);x=I(xl,xh)
    if s.l==s.h==1 and n>=20 and m<=79:
        a=I(max(a.l,(I(1667)/5000).l),min(a.h,1-2.**-18));y=I(max(y.l,(I(21)/20).l),y.h)
        if a.l>a.h or y.l>y.h:return dict(certified=True,pending=[],methods={'prior or uniform collar':1},nodes=0)
    if not any(a.l<=w[1] and a.h>=w[0] and y.l<=w[3] and y.h>=w[2] for k in range(n,m+1) for w in raw[k]):
        return dict(certified=True,pending=[],methods={'native covered':1},nodes=0)
    yes,why,x,nodes=test(n,m,a,y,x,s,opt.grid,opt.angles,opt.panels,opt.depth,opt.budget,opt.max_a,opt.method,opt.sub)
    leaves=[] if yes else [[n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h)]]
    return dict(certified=yes,pending=leaves,methods={why:1} if yes else {},nodes=nodes)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('source',type=Path);parser.add_argument('dest',type=Path);parser.add_argument('lo',type=int);parser.add_argument('hi',type=int)
    parser.add_argument('--prior',type=Path);parser.add_argument('--index',nargs=2,type=int);parser.add_argument('--target',nargs=2,type=int,default=[1,1])
    parser.add_argument('--grid',type=int,default=16);parser.add_argument('--angles',type=int,default=5);parser.add_argument('--panels',type=int,default=36)
    parser.add_argument('--depth',type=int,default=8);parser.add_argument('--budget',type=int,default=90);parser.add_argument('--max-a',type=float)
    parser.add_argument('--method',choices=('middle','angular','both'),default='middle');parser.add_argument('--sub',type=int,default=8)
    o=parser.parse_args();s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1]
    if o.max_a is None:o.max_a=.94000000001 if o.method=='middle' else 1.-1.e-10
    band=(o.lo,o.hi);raw=native_roots(o.source,*band)
    roots=partition(raw,s) if not o.prior else [v for t in o.prior.read_text().splitlines() for v in json.loads(t)['pending']]
    o.dest.parent.mkdir(parents=True,exist_ok=True);done={json.loads(t)['index'] for t in o.dest.read_text().splitlines()} if o.dest.exists() else set()
    libs=[os.environ.get('TZ_MIDDLE_LIBRARY','midtrace.dll'),os.environ.get('TZ_TAG_LIBRARY','tag_moments.dll')]
    if o.method!='middle':libs.append(os.environ.get('TZ_ANGULAR_LIBRARY','angulartrace.dll'))
    meta=dict(target=o.target,grid=o.grid,angles=o.angles,panels=o.panels,depth=o.depth,budget=o.budget,method=o.method,sub=o.sub,libs={f:hashlib.sha256((root/'baseline'/f).read_bytes()).hexdigest() for f in libs})
    for i,v in enumerate(roots):
        if i in done or o.index and not(o.index[0]<=i<=o.index[1]):continue
        st=monotonic();res=run(raw,band,v,s,o)
        res.update(index=i,root=v,band=band,seconds=monotonic()-st,settings=meta)
        with o.dest.open('a') as f:f.write(json.dumps(res)+'\n')
        if i%80==0:print(i,len(roots),flush=True)
