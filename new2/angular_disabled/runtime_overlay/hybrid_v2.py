"""Subdivide degree, mark, radial variance and real trace using complementary exact tests."""
import argparse,hashlib,json,os
from collections import Counter
from pathlib import Path
from time import monotonic
import numpy as np
from outward import I
from fast_tag import root,early,direct,domain,pick
from integrated_band import direct as integrated
from oldjoint import test as older
from sharp_native import enclose,scalar
from interval_roots import native_roots
from variance_sweep import clip as variance_clip


def run(box,s,opt):
    methods=Counter();pending=[];nodes=0;sharp=opt.target==[1,1];worst={}
    def ranges(values):
        spans=[]
        for k in values:
            if spans and k==spans[-1][1]+1:spans[-1][1]=k
            else:spans.append([k,k])
        return spans
    def visit(n,m,a,y,x,depth):
        nonlocal nodes
        nodes+=1;N=I(n,m);sharp_top=1-2.**-18 if sharp else 1.
        a=I(max(a.l,(I(1667)/5000).l),min(a.h,sharp_top));y=I(max(y.l,(I(21)/20).l),y.h)
        if a.l>a.h or y.l>y.h:methods['prior/collar']+=1;return
        if not sharp:
            delta=3*(1-s)/(2*(y+N*(1+s/2).sq()));a=I(a.l,min(a.h,(1-delta).h))
            if a.l>a.h:methods['boundary trace']+=1;return
        if getattr(opt,'native_map',None):
            feasible=[];intervals=[]
            for k in range(n,m+1):
                spans=[(max(y.l,L),min(y.h,H)) for l,h,L,H in opt.native_map[k] if l<=a.h and h>=a.l and L<=y.h and H>=y.l]
                if spans:feasible.append(k);intervals.extend(spans)
            if not feasible:methods['native degree sections']+=1;return
            if len(feasible)<m-n+1:
                methods['native degree sections']+=m-n+1-len(feasible)
                for lo,hi in ranges(feasible):visit(lo,hi,a,y,x,depth)
                return
            merged=[]
            for l,h in sorted(intervals):
                if merged and l<=merged[-1][1]:merged[-1][1]=max(h,merged[-1][1])
                else:merged.append([l,h])
            if len(merged)>1:
                for l,h in merged:visit(n,m,a,I(l,h),x,depth)
                return
            y=I(*merged[0])
        x=enclose(N,a,y,x,s)
        if x.l>x.h:methods['trace']+=1;return
        fixed=variance_clip(n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h),s)
        if fixed is None:methods['reflected variance']+=1;return
        y=I(fixed[4],fixed[5]);x=I(fixed[6],fixed[7])
        yes,_=early(N,a,s,y,x,72)
        if yes:methods['radial cancellation']+=1;return
        if n==m or m-n<=2 or getattr(opt,'discrete',False):
            args=tuple(float(v) for t in (a,s,y,x) for v in (t.l,t.h))
            if getattr(opt,'discrete',False):
                remaining=[k for k in range(n,m+1) if scalar(k,*args,32)!=1]
                if len(remaining)<m-n+1:
                    methods['native trace integral']+=m-n+1-len(remaining)
                    for lo,hi in ranges(remaining):visit(lo,hi,a,y,x,depth)
                    return
            elif all(scalar(k,*args,32)==1 for k in range(n,m+1)):methods['native trace integral']+=1;return
        if sharp and a.h>.95:
            from newton_collar import test as newton
            yes,_=newton(N,a,y,x)
            if yes:methods['Newton collar']+=1;return
        yes,xcut=domain(N,a,s,y,x,opt.grid,opt.angles,1)
        if yes:methods['moment domain']+=1;return
        x=I(max(x.l,xcut[0]),min(x.h,xcut[1]));
        if x.l>x.h:methods['moment trace']+=1;return
        if getattr(opt,'pick',0):
            yes,why,_=pick(N,a,s,y,x,opt.grid,opt.angles,opt.pick-1)
            if yes:methods[why]+=1;return
        if opt.old and a.l*s.l<.945:
            yes,why,x,_=older(n,m,a,y,x,s,opt.grid,opt.angles,opt.old,10,140,1.-1.e-10,'both',8)
            if yes:methods[why]+=1;return
        yes,inte=integrated(N,a,s,y,x,opt.grid,opt.angles,opt.panels)
        if yes:methods['integrated radial defect']+=1;return
        flags=(0,1) if opt.two else (0,)
        yes,tag=direct(N,a,s,y,x,opt.grid,opt.angles,opt.panels,flags)
        if yes:methods[tag['method']]+=1;return
        x=I(max(x.l,tag['trace'][0]),min(x.h,tag['trace'][1]))
        if x.l>x.h:methods['tagged trace']+=1;return
        if sharp and a.h>.975 and x.l>.95 and N.h*(1-a.l)<1.45:
            from hurwitz_radial import test as halfplane
            yes,_=halfplane(N,a,y,x)
            if yes:methods['combined Newton defect']+=1;return
        if opt.level and (depth==0 or (a.l>.97 and x.l>.88)):
            yes,xcut=domain(N,a,s,y,x,opt.grid,opt.angles,opt.level)
            if yes:methods['stratified moment domain']+=1;return
            x=I(max(x.l,xcut[0]),min(x.h,xcut[1]));
            if x.l>x.h:methods['stratified trace']+=1;return
        if depth==0:
            pending.append([n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h)])
            return
        sizes=((m-n)*2.35/n,(a.h-a.l)/max(.012,min(.23,.72*(1-a.l))),
               (y.h-y.l)/max(.48,y.l-.74),3.7*(x.h-x.l))
        axis=int(np.argmax(sizes));
        if max(sizes)<=0:
            pending.append([n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h)]);return
        if axis==0:
            k=(n+m)//2;visit(n,k,a,y,x,depth-1);visit(k+1,m,a,y,x,depth-1);return
        vs=[a,y,x];old=vs[axis-1];mid=float((old.l+old.h)*.5)
        for sub in (I(old.l,mid),I(mid,old.h)):
            vs[axis-1]=sub;visit(n,m,*vs,depth-1)
    n,m,l,h,L,H,u,v=box[:8];visit(n,m,I(l,h),I(L,H),I(u,v),opt.depth)
    return dict(certified=not pending,pending=pending,nodes=nodes,methods=dict(methods))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('prior',type=Path);p.add_argument('dest',type=Path);p.add_argument('band',nargs=2,type=int)
    p.add_argument('--target',nargs=2,type=int,default=[1,1]);p.add_argument('--grid',type=int,default=18);p.add_argument('--angles',type=int,default=6);p.add_argument('--panels',type=int,default=29)
    p.add_argument('--depth',type=int,default=3);p.add_argument('--level',type=int,default=2);p.add_argument('--old',type=int,default=42);p.add_argument('--two',action='store_true');p.add_argument('--index',nargs=2,type=int)
    p.add_argument('--pick',type=int,default=0)
    p.add_argument('--discrete',action='store_true');p.add_argument('--slabs',type=Path)
    p.add_argument('--reverse',action='store_true')
    opt=p.parse_args();s=I(1) if opt.target==[1,1] else I(opt.target[0])/opt.target[1]
    if opt.slabs:opt.native_map=native_roots(opt.slabs,*opt.band)
    jobs=[u for line in opt.prior.read_text().splitlines() if line.endswith('}') for u in json.loads(line)['pending']]
    opt.dest.parent.mkdir(parents=True,exist_ok=True);done={json.loads(z)['index'] for z in opt.dest.read_text().splitlines()} if opt.dest.exists() else set()
    name=os.environ.get('TZ_TAG_LIBRARY','tag_hull.dll');meta=dict(target=opt.target,grid=opt.grid,angles=opt.angles,panels=opt.panels,depth=opt.depth,level=opt.level,two=opt.two,old=opt.old,library=name,binary=hashlib.sha256((root/'baseline'/name).read_bytes()).hexdigest())
    meta.update(pick=opt.pick,discrete=opt.discrete,slabs=opt.slabs.name if opt.slabs else None)
    order=range(len(jobs)-1,-1,-1) if opt.reverse else range(len(jobs))
    for i in order:
        box=jobs[i]
        if i in done or opt.index and not(opt.index[0]<=i<=opt.index[1]):continue
        st=monotonic();record=run(box,s,opt);record.update(index=i,root=box,band=opt.band,settings=meta,seconds=monotonic()-st)
        with opt.dest.open('a') as output:output.write(json.dumps(record)+'\n')
        if i%40==0:print(i,len(jobs),flush=True)
