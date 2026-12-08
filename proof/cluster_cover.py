"""Try whole bounding rectangles of nearby unresolved boxes before refining the members."""
import argparse
import hashlib
import json
import math
import os
from collections import Counter,defaultdict
from pathlib import Path
from time import monotonic
from types import SimpleNamespace
os.environ.setdefault('TZ_TAG_LIBRARY','tag_hull.dll')
from outward import I
from interval_roots import native_roots
from fast_tag import direct,domain,early,root
from integrated_band import direct as integrated
from oldjoint import test as older
from sharp_native import enclose,scalar
from hybrid_cover import run as full_test

def bound(cells):
    return tuple(f(v[j] for v in cells) for j,f in enumerate([min,max,min,max,min,max,min,max]))

def features(v):
    l,h,a,b,u,w,x,z=v
    return (math.log((l+h)/2)/.20,-math.log(max(.00005,1-(a+b)/2)+.001)/.18,
            math.log(max(.05,(u+w)/2-.65))/.16,(x+z)/.18)

def divide(cells):
    features_all=[features(v) for v in cells]
    span=[max(o)-min(o) for o in zip(*features_all)]
    axis=max(range(4),key=lambda i:span[i])
    pairs=sorted(zip(features_all,cells),key=lambda p:(p[0][axis],p[1]))
    mid=len(pairs)//2
    return [v for _,v in pairs[:mid]],[v for _,v in pairs[mid:]]

def clipped(v,s,target,raw,collars):
    n,m,al,ah,yl,yh,xl,xh=v
    al=max(al,float((I(1667)/5000).l));yl=max(yl,float((I(21)/20).l))
    if al>ah or yl>yh:return None
    valid=[]
    for k in range(n,m+1):
        overlaps=[(max(al,a),min(ah,b),max(yl,l),min(yh,r)) for a,b,l,r in raw[k] if a<=ah and b>=al and l<=yh and r>=yl]
        if overlaps:valid.append((k,overlaps))
    if not valid:return None
    n,m=valid[0][0],valid[-1][0]
    allrects=[c for k,cells in valid for c in cells]
    a=I(min(c[0] for c in allrects),max(c[1] for c in allrects))
    y=I(min(c[2] for c in allrects),max(c[3] for c in allrects))
    s2=s.sq();N=I(n,m)
    y=I(y.l,min(y.h,float((s2+(N-1)*(s-1/(1+a)).pos().sq()).h)))
    if y.l>y.h:return None
    if target==(1,1):
        exp=2
        for k,_ in valid:
            low=float(y.l);top=min(float(y.h),1+(k-1)/4);found=False
            if low>top:continue
            for l,r,d in collars[k]:
                if l>low:break
                if r<low:continue
                found=True;low=max(low,r);exp=max(exp,d)
                if low>=top:break
            if not found or low<top:exp=max(exp,18)
        ah=min(float(a.h),1-2.**(-exp))
    else:
        delta=3*(1-s)/(2*(y+N*(1+s/2).sq()));ah=min(float(a.h),float((1-delta).h))
    a=I(a.l,ah)
    if a.l>a.h:return None
    cap=float((10*y/11).sqrt().h)
    x=I(max(xl,-cap),min(xh,cap))
    if x.l>x.h:return None
    x=enclose(N,a,y,x,s)
    if x.l>x.h:return None
    return n,m,N,a,y,x

def prove(v,s,target,raw,collars,strong,data=None):
    if data is None:data=clipped(v,s,target,raw,collars)
    if data is None:return 'source, collar or trace bound'
    n,m,N,a,y,x=data
    yes,_=early(N,a,s,y,x,50)
    if yes:return 'radial cancellation'
    args=tuple(float(t) for iv in (a,s,y,x) for t in (iv.l,iv.h))
    if all(scalar(k,*args,24)==1 for k in range(n,m+1)):return 'scalar trace integral'
    g,ang,pan=(16,5,26) if strong else (10,3,18)
    if (a*s).h<.942:
        yes,method,x,_=older(n,m,a,y,x,s,g,ang,44 if strong else 28,8,90 if strong else 35,1.-1.e-10,'both',7)
        if yes:return method
    yes,info=direct(N,a,s,y,x,g,ang,pan,(0,1))
    if yes:return info['method']
    x=I(max(float(x.l),info['trace'][0]),min(float(x.h),info['trace'][1]))
    if x.l>x.h:return 'tagged trace'
    if strong:
        yes,_=integrated(N,a,s,y,x,g,ang,pan)
        if yes:return 'integrated radial defect'
        yes,_=domain(N,a,s,y,x,g,ang,2)
        if yes:return 'stratified moment domain'
    return None

def process(o):
    meta={'target':list(o.target),'algorithm':'cluster-cover-1','library':os.environ['TZ_TAG_LIBRARY']}
    meta['binary']=hashlib.sha256((root/'baseline'/meta['library']).read_bytes()).hexdigest()
    raw=native_roots(o.source,*o.band);s=I(1) if o.target==(1,1) else I(o.target[0])/o.target[1]
    byN=defaultdict(list)
    for line in (root/'collar_combined2.jsonl').read_text().splitlines():
        row=json.loads(line);l,h=row['Y']
        for k in range(row['N'][0],row['N'][1]+1):byN[k].append((l,h,row['exponent']))
    for a in byN.values():a.sort()
    source=[tuple(r) for line in o.prior.read_text().splitlines() if line.endswith('}') for r in json.loads(line)['pending']]
    groups=defaultdict(list)
    for v in sorted(set(source)):
        f=features(v);groups[tuple(math.floor(k) for k in f[1:])].append(v)
    groups=sorted(groups.values(),key=lambda g:(-len(g),g[0]))
    if o.shard:groups=groups[o.shard[0]::o.shard[1]]
    if o.skip:groups=groups[o.skip:]
    if o.limit:groups=groups[:o.limit]
    o.dest.parent.mkdir(parents=True,exist_ok=True)
    known={}
    if o.dest.exists():
        for line in o.dest.read_text().splitlines():
            if line.endswith('}'):
                old=json.loads(line);known[tuple(old['root'])]=old
    settings=SimpleNamespace(target=list(o.target),grid=16,angles=5,panels=25,depth=o.depth,
                            level=2,old=44,two=True,pick=0,discrete=True,native_map=raw)
    def write(box,result,size,tic):
        row=dict(index=len(known),root=list(box),band=o.band,settings=meta,seconds=monotonic()-tic,members=size,**result)
        with o.dest.open('a') as out:out.write(json.dumps(row)+'\n')
        known[box]=row
    def attempt(cells):
        box=bound(cells);old=known.get(box)
        if old is not None and (old['certified'] or len(cells)==1):return
        if len(cells)>25:
            for part in divide(cells):attempt(part)
            return
        tic=monotonic()
        method=prove(box,s,o.target,raw,byN,False)
        if not method and len(cells)<=6:method=prove(box,s,o.target,raw,byN,True)
        if method:
            write(box,dict(certified=True,pending=[],nodes=1,methods={method:1}),len(cells),tic)
        elif len(cells)>1:
            for part in divide(cells):attempt(part)
        else:
            reduced=clipped(box,s,o.target,raw,byN)
            n,m,N,a,y,x=reduced
            child=tuple([n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h)])
            result=full_test(child,s,settings)
            write(box,result,1,tic)
    for i,g in enumerate(groups):
        attempt(g)
        if i%20==0:print(i,len(groups),len(known),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('prior',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('band',nargs=2,type=int);p.add_argument('--target',nargs=2,type=int,default=[1,1])
    p.add_argument('--shard',nargs=2,type=int);p.add_argument('--limit',type=int);p.add_argument('--skip',type=int,default=0);p.add_argument('--depth',type=int,default=2)
    o=p.parse_args();o.target=tuple(o.target);process(o)
