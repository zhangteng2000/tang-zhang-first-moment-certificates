"""Adaptive closed-box proof with geometric subdivisions in the distance to the unit circle."""
import argparse,hashlib,json,math,os
from collections import Counter,defaultdict
from pathlib import Path
from time import monotonic
from types import SimpleNamespace
os.environ.setdefault('TZ_TAG_LIBRARY','tag_contact2.dll')
os.environ.setdefault('TZ_SCALAR_LIBRARY','scalar_fast.dll')
from cluster_cover import clipped as old_clip,prove,root
from hybrid_v2 import run as full
from variance_sweep import clip as variance_clip
def clipped(box,s,target,raw,collars):
    data=old_clip(box,s,target,raw,collars)
    if data is None:return None
    n,m,N,a,y,x=data
    fixed=variance_clip(n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h),s)
    if fixed is None:return None
    return n,m,N,a,I(fixed[4],fixed[5]),I(fixed[6],fixed[7])

from interval_roots import native_roots
from outward import I
def result(v,s,target,raw,collars,maxdepth):
    counts=Counter();leaves=[];nodes=0
    def visit(box,d):
        nonlocal nodes
        nodes+=1
        data=clipped(box,s,target,raw,collars)
        if data is None:counts['source, collar or reflected variance']+=1;return
        l,h,N,a,y,x=data
        al,ah,yl,yh,xl,xh=map(float,(a.l,a.h,y.l,y.h,x.l,x.h))
        v=(l,h,al,ah,yl,yh,xl,xh)
        near=al>.87 and target==(1,1)
        wa=(math.log((1-al+2.**-20)/(1-ah+2.**-20))/.42 if near else (ah-al)/.085)
        wy=math.log((yh-.76)/(yl-.76))/.58
        offset=.32*(1-al)+.003
        wx=(math.log((1-xl+offset)/(1-xh+offset))/.80 if near and xl>.65 else (xh-xl)/.19)
        wn=math.log(h/l)/.2
        sizes=[wn,wa,wy,wx]
        method=prove(v,s,target,raw,collars,False,data)
        if method:counts[method]+=1;return
        if max(sizes)<2.35 or d<=2:
            method=prove(v,s,target,raw,collars,True,data)
            if method:counts[method]+=1;return
        if near and ah>.99 and xl>.90 and h*(1-al)<.8:
            from newton_collar import test as newton
            if newton(N,a,y,x)[0]:counts['third Newton estimate']+=1;return
        if d==0 or max(sizes)<1.e-12:
            opt=SimpleNamespace(target=list(target),grid=21,angles=6,panels=32,depth=2,level=3,old=52,two=True,pick=0,discrete=True,native_map=raw)
            res=full(v,s,opt);leaves.extend(res['pending']);counts.update(res['methods']);nodes+=res['nodes'];return
        axis=max(range(4),key=lambda j:sizes[j])
        if axis==0:
            middle=(l+h)//2;visit((l,middle,*v[2:]),d-1);visit((middle+1,h,*v[2:]),d-1);return
        k=axis*2;lo,hi=v[k:k+2]
        if axis==1 and near:cut=1+2.**-20-math.sqrt((1-lo+2.**-20)*(1-hi+2.**-20))
        elif axis==2:cut=.76+math.sqrt((lo-.76)*(hi-.76))
        elif axis==3 and near and xl>.65:cut=1+offset-math.sqrt((1-lo+offset)*(1-hi+offset))
        else:cut=(lo+hi)*.5
        if not lo<cut<hi:cut=(lo+hi)*.5
        if not lo<cut<hi:leaves.append(list(v));return
        left=list(v);right=list(v);left[k+1]=cut;right[k]=cut
        visit(tuple(left),d-1);visit(tuple(right),d-1)
    visit(tuple(v),maxdepth)
    return dict(certified=not leaves,pending=leaves,nodes=nodes,methods=dict(counts))
def main():
    p=argparse.ArgumentParser();p.add_argument('native',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('band',nargs=2,type=int);p.add_argument('--prior',type=Path)
    p.add_argument('--target',nargs=2,type=int,default=[1,1]);p.add_argument('--depth',type=int,default=6)
    p.add_argument('--index',nargs=2,type=int);p.add_argument('--shard',nargs=2,type=int,default=[0,1])
    p.add_argument('--reverse',action='store_true');o=p.parse_args();o.target=tuple(o.target)
    s=I(1) if o.target==(1,1) else I(o.target[0])/o.target[1];raw=native_roots(o.native,*o.band)
    collars=defaultdict(list)
    for line in (root/'collar_combined2.jsonl').read_text().splitlines():
        r=json.loads(line)
        for n in range(r['N'][0],r['N'][1]+1):collars[n].append((*r['Y'],r['exponent']))
    for a in collars.values():a.sort()
    if o.prior:
        jobs=[v for line in o.prior.read_text().splitlines() if line.endswith('}') for v in json.loads(line)['pending']]
    else:
        jobs=[[n,n,*cell,-float(s.h),float(s.h)] for n,cells in raw.items() for cell in cells]
    todo=range(len(jobs)-1,-1,-1) if o.reverse else range(len(jobs))
    o.dest.parent.mkdir(parents=True,exist_ok=True)
    existing={}
    if o.dest.exists():
        for ln in o.dest.read_text().splitlines():
            if ln.endswith('}'):
                r=json.loads(ln);existing[r['index']]=r['root']
    meta=dict(target=list(o.target),algorithm='adaptive-proof-2',depth=o.depth,libraries={})
    for env in ['TZ_TAG_LIBRARY','TZ_SCALAR_LIBRARY']:
        name=os.environ[env];meta['libraries'][name]=hashlib.sha256((root/'baseline'/name).read_bytes()).hexdigest()
    for j in todo:
        if j%o.shard[1]!=o.shard[0] or o.index and not o.index[0]<=j<=o.index[1]:continue
        v=jobs[j]
        if j in existing:
            if existing[j]!=v:raise ValueError(('source changed',j))
            continue
        t=monotonic();row=result(v,s,o.target,raw,collars,o.depth)
        row.update(index=j,root=v,band=o.band,settings=meta,seconds=monotonic()-t)
        with o.dest.open('a') as f:f.write(json.dumps(row)+'\n')
        if j%30==0:print(j,len(jobs),len(row['pending']),flush=True)
if __name__=='__main__':main()
