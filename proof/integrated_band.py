"""Directed radial integration with conditional angular defects."""
import argparse,ctypes,hashlib,json,os
from pathlib import Path
from time import monotonic
import numpy as np
from outward import I
from fast_tag import root,point,early
from sharp_native import enclose
from interval_roots import native_roots,partition

name=os.environ.get('TZ_TAG_LIBRARY','tag_integral.dll');dll=ctypes.CDLL(str(root/'baseline'/name))
entry=dll.tz_integrated;entry.argtypes=[point,ctypes.c_int,ctypes.c_int,ctypes.c_int,point,point];entry.restype=ctypes.c_int

def direct(N,a,s,y,x,grid,angles,panels):
    p=np.array([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    ts=np.linspace(0.,1.,panels+1)**1.55;ts[0]=0.;ts[-1]=1.;out=np.array([np.inf])
    code=entry(p,grid,angles,panels,ts,out)
    return code==1,float(out[0])

def diagnose(grid,angles,panels):
    cases=[(76,79,.5078125,.51171875,1.4,1.475,.08654,.10831),(79,79,.508,.508,1.43,1.43,.095,.095),
           (21,27,.97,.973,4.5,5.2,.93,.97),(25,25,.972,.9722,4.8,4.801,.952,.953),
           (49,49,.78,.7801,5.78,5.80,.22,.221)]
    for r in cases:
        n,m,a,b,y,Y,x,X=r;st=monotonic();ans,scr=direct(I(n,m),I(a,b),I(1),I(y,Y),I(x,X),grid,angles,panels)
        print(json.dumps(dict(case=r,yes=ans,excess=scr,secs=monotonic()-st)),flush=True)

def replay_controls(p,grid,angles,panels,num):
    data=[json.loads(v) for v in p.read_text(encoding='utf-8-sig').splitlines() if v.strip()]
    margin=np.inf
    for r in data[:num]:
        box=lambda v:I(v-2.e-7,v+2.e-7)
        yes,ex=direct(I(r['N']),box(r['a']),box(r['s']),box(r['y']),box(r['x']),grid,angles,panels)
        if yes:raise AssertionError((r,ex))
        margin=min(margin,ex)
    print(json.dumps(dict(actual_checks=min(len(data),num),minimum_excess=margin)),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path);p.add_argument('--dest',type=Path);p.add_argument('--band',nargs=2,type=int);p.add_argument('--prior',type=Path)
    p.add_argument('--target',nargs=2,type=int,default=[1,1]);p.add_argument('--grid',type=int,default=18);p.add_argument('--angles',type=int,default=5);p.add_argument('--panels',type=int,default=27);p.add_argument('--index',nargs=2,type=int)
    p.add_argument('--controls',type=Path);p.add_argument('--count',type=int,default=35);p.add_argument('--diagnose',action='store_true')
    o=p.parse_args()
    if o.diagnose:diagnose(o.grid,o.angles,o.panels)
    if o.controls:replay_controls(o.controls,o.grid,o.angles,o.panels,o.count)
    if not o.source:raise SystemExit(0)
    n,m=o.band;s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1];raw=native_roots(o.source,n,m)
    jobs=partition(raw,s) if not o.prior else [w for l in o.prior.read_text().splitlines() for w in json.loads(l)['pending']]
    o.dest.parent.mkdir(parents=True,exist_ok=True);done={json.loads(v)['index'] for v in o.dest.read_text().splitlines()} if o.dest.exists() else set()
    meta=dict(target=o.target,grid=o.grid,angles=o.angles,panels=o.panels,library=name,binary=hashlib.sha256((root/'baseline'/name).read_bytes()).hexdigest())
    for i,box in enumerate(jobs):
        if i in done or o.index and not(o.index[0]<=i<=o.index[1]):continue
        if len(box)==4:n,m=o.band;al,ah,yl,yh=box;xl,xh=-float(s.h),float(s.h)
        else:n,m,al,ah,yl,yh,xl,xh=box[:8]
        st=monotonic();y=I(max(yl,(I(21)/20).l),yh);a=I(max(al,(I(1667)/5000).l),min(ah,1-2.**-18) if o.target==[1,1] else ah);x=I(xl,xh)
        yes=a.l>a.h or y.l>y.h;key='prior or collar';ex=None
        if not yes:
            x=enclose(I(n,m),a,y,x,s);yes=x.l>x.h;key='trace'
        if not yes:
            yes,_=early(I(n,m),a,s,y,x,56);key='radial cancellation'
        if not yes:
            yes,ex=direct(I(n,m),a,s,y,x,o.grid,o.angles,o.panels);key='moment domain' if ex==-2 else 'integrated radial defect'
        pending=[] if yes else [[n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h),ex]]
        out=dict(index=i,root=box,band=o.band,pending=pending,certified=bool(yes),methods={key:1} if yes else {},seconds=monotonic()-st,excess=ex,settings=meta)
        with o.dest.open('a') as f:f.write(json.dumps(out)+'\n')
        if i%80==0:print(i,len(jobs),flush=True)
