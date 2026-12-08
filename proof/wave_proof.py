"""Screen a whole wave of remaining boxes with separate integer degrees and a bounded spatial tree."""
import argparse,hashlib,json,math,os,random
from collections import Counter,defaultdict
from pathlib import Path
from time import monotonic
os.environ.setdefault('TZ_TAG_LIBRARY','tag_contact2.dll')
os.environ.setdefault('TZ_SCALAR_LIBRARY','scalar_fast.dll')
from adaptive_v2 import clipped
from cluster_cover import root
from interval_roots import native_roots
from outward import I
from fast_tag import direct,early,domain
from oldjoint import test as older
from sharp_native import scalar
from coverage_geometry import condensed

def close_one(box,s,target,raw,collars,levels):
    counts=Counter();nodes=0
    def data_of(v):
        d=clipped(v,s,target,raw,collars)
        if d is None:return None
        n,m,N,a,y,x=d
        return (n,m,float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h))
    def strengthened(v,depth):
        nonlocal nodes
        nodes+=1;d=data_of(v)
        if d is None:counts['reflected variance or native domain']+=1;return []
        n,m,al,ah,yl,yh,xl,xh=d
        N,a,y,x=I(n,m),I(al,ah),I(yl,yh),I(xl,xh)
        yes,_=early(N,a,s,y,x,46)
        if yes:counts['radial cancellation']+=1;return []
        g,k,p=(14,4,20) if depth else (16,5,25)
        if (a*s).h<.947:
            yes,name,x,_=older(n,m,a,y,x,s,g,k,40,9,75,1.-1.e-10,'both',7)
            if yes:counts[name]+=1;return []
        yes,tag=direct(N,a,s,y,x,g,k,p,(0,1))
        if yes:counts[tag['method']]+=1;return []
        xl=max(float(x.l),tag['trace'][0]);xh=min(float(x.h),tag['trace'][1])
        if xl>xh:counts['trace']+=1;return []
        if depth==0:
            if al>.965 or yh>6:
                yes,xc=domain(N,a,s,y,I(xl,xh),g,k,1)
                if yes:counts['moment domain']+=1;return []
                xl=max(xl,xc[0]);xh=min(xh,xc[1])
                if xl>xh:counts['moment trace']+=1;return []
            return [(n,m,al,ah,yl,yh,xl,xh)]
        v=(n,m,al,ah,yl,yh,xl,xh);off=.22*(1-al)+.003
        near=al>.88 and target==(1,1)
        sizes=[(m-n)/max(1.,.095*n),
               math.log((1-al+2.**-20)/(1-ah+2.**-20))/.4 if near else (ah-al)/.05,
               math.log((yh-.74)/(yl-.74))/.36,
               math.log((1-xl+off)/(1-xh+off))/.65 if near and xl>.65 else (xh-xl)/.105]
        k=max(range(4),key=sizes.__getitem__)
        if sizes[k]<.12:return [v]
        if k==0:
            mid=(n+m)//2;return strengthened((n,mid,*v[2:]),depth-1)+strengthened((mid+1,m,*v[2:]),depth-1)
        i=2*k;l,h=v[i:i+2]
        if k==1 and near:mid=1+2.**-20-math.sqrt((1-l+2.**-20)*(1-h+2.**-20))
        elif k==2:mid=.74+math.sqrt((l-.74)*(h-.74))
        elif k==3 and near and xl>.65:mid=1+off-math.sqrt((1-l+off)*(1-h+off))
        else:mid=(l+h)/2
        if not l<mid<h:mid=(l+h)/2
        if not l<mid<h:return [v]
        A=list(v);B=list(v);A[i+1]=mid;B[i]=mid
        return strengthened(tuple(A),depth-1)+strengthened(tuple(B),depth-1)
    n,m,*b=box;groups=[]
    for j in range(n,m+1):
        z=data_of((j,j,*b));nodes+=1
        if z is None:counts['integer native or reflection']+=1;continue
        _,_,a,h,y,H,x,X=z
        args=(a,h,float(s.l),float(s.h),y,H,x,X)
        if scalar(j,*args,28)==1:counts['scalar trace integral']+=1;continue
        if groups and groups[-1][1]==j-1 and j-groups[-1][0]<4 and abs(x-groups[-1][6])<.08:
            q=groups.pop();z=(q[0],j,min(q[2],a),max(q[3],h),min(q[4],y),max(q[5],H),min(q[6],x),max(q[7],X))
        groups.append(z)
    pending=condensed(v for g in groups for v in strengthened(g,levels))
    return dict(certified=not pending,pending=pending,methods=dict(counts),nodes=nodes)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('native',type=Path);p.add_argument('inputs',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('--target',type=int,nargs=2,default=[1,1]);p.add_argument('--shard',type=int,nargs=2,default=[0,1]);p.add_argument('--level',type=int,default=1)
    p.add_argument('--min-degree',type=int,default=28);p.add_argument('--max-degree',type=int,default=79);o=p.parse_args()
    s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1];target=tuple(o.target)
    raw=native_roots(o.native,o.min_degree,o.max_degree);collars=defaultdict(list)
    for line in (root/'collar_combined2.jsonl').read_text().splitlines():
        z=json.loads(line)
        for n in range(z['N'][0],z['N'][1]+1):collars[n].append((*z['Y'],z['exponent']))
    for cs in collars.values():cs.sort()
    items=set()
    for f in sorted(o.inputs.glob('*.jsonl')):
        for line in f.read_text().splitlines():
            if line.endswith('}'):
                for box in json.loads(line)['pending']:
                    n,m=box[:2];n=max(n,o.min_degree);m=min(m,o.max_degree)
                    if n<=m:items.add((n,m,*box[2:8]))
    items=sorted(items);random.Random(15348).shuffle(items)
    o.dest.parent.mkdir(exist_ok=True,parents=True);known=set()
    if o.dest.exists():known={tuple(row['root']) for line in o.dest.read_text().splitlines() if line.endswith('}') and (row:=json.loads(line))}
    metadata=dict(target=list(target),algorithm='integer-wave-1',level=o.level,libraries={})
    for lib in [os.environ['TZ_TAG_LIBRARY'],os.environ['TZ_SCALAR_LIBRARY'],'variance_trace.dll']:
        metadata['libraries'][lib]=hashlib.sha256((root/'baseline'/lib).read_bytes()).hexdigest()
    for j in range(o.shard[0],len(items),o.shard[1]):
        v=items[j]
        if v in known:continue
        t=monotonic();z=close_one(v,s,target,raw,collars,o.level)
        z.update(index=j,root=v,band=list(v[:2]),settings=metadata,seconds=monotonic()-t)
        with o.dest.open('a') as out:out.write(json.dumps(z)+'\n')
    print('completed',o.shard,len(items),flush=True)
