"""Use a historical method name to propose a fresh, fully specified interval calculation."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import os
from pathlib import Path
from time import monotonic

os.environ.setdefault('TZ_TAG_LIBRARY','tag_contact2.dll')
os.environ.setdefault('TZ_SCALAR_LIBRARY','scalar_fast.dll')
from adaptive_v2 import clipped
from cluster_cover import root
from fast_tag import direct, domain, early
from integrated_band import direct as integrated
from interval_roots import native_roots
from newton_collar import test as newton
from oldjoint import test as older
from outward import I
from sharp_native import scalar


def calculation(box,cfg,raw,collars):
    s=I(1)
    data=clipped(tuple(box),s,(1,1),raw,collars)
    def closed(why,nodes=1):
        return dict(certified=True,pending=[],nodes=nodes,methods={why:1})
    if data is None:return closed('native support or reflected variance')
    n,m,N,a,y,x=data
    if early(N,a,s,y,x,52)[0]:return closed('radial cancellation')
    k=cfg['test'];g=cfg['grid'];ang=cfg['angles'];pan=cfg['panels']
    bounds=(float(x.l),float(x.h))
    if k=='angular':
        yes,method,x,nodes=older(n,m,a,y,x,s,g,ang,pan,cfg['depth'],cfg['budget'],1.-1.e-10,'both',cfg['sub'])
        if yes:return closed(method,nodes+1)
        bounds=(float(x.l),float(x.h))
    elif k=='domain':
        yes,bounds=domain(N,a,s,y,x,g,ang,2)
        if yes:return closed('moment domain')
    elif k=='integrated':
        if integrated(N,a,s,y,x,g,ang,pan)[0]:return closed('integrated radial defect')
    elif k=='newton':
        if newton(N,a,y,x)[0]:return closed('third Newton estimate')
    elif k=='scalar':
        args=tuple(float(v) for t in (a,s,y,x) for v in (t.l,t.h))
        if all(scalar(j,*args,32)==1 for j in range(n,m+1)):return closed('scalar trace integral')
    elif k=='direct':
        yes,tag=direct(N,a,s,y,x,g,ang,pan,(0,1))
        if yes:return closed(tag['method'])
        bounds=tag['trace']
    else:raise ValueError(k)
    lo,hi=max(float(x.l),bounds[0]),min(float(x.h),bounds[1])
    if lo>hi:return closed('moment trace')
    return dict(certified=False,pending=[[n,m,float(a.l),float(a.h),float(y.l),float(y.h),lo,hi]],
                nodes=1,methods={})


def proposals(rows):
    todo=[]
    for e in rows:
        def rank(v):
            return (int(v['c']),-v['holes'],-(v.get('nodes') or 1))
        r=max(e['rows'],key=rank)
        cfg=r['s'];meth=r['m'];text=' '.join(meth).lower()
        if 'integrated radial' in text:kind='integrated'
        elif 'tagged' in text or 'direct support' in text:kind='direct'
        elif 'middle integral' in text or 'angular integral' in text:kind='angular'
        elif 'newton' in text:kind='newton'
        elif 'native trace' in text or 'native x' in text:kind='scalar'
        elif any(k in text for k in ('domain','coefficient','stratified','trace')):kind='domain'
        elif 'middle' in r['origin'] or 'angular' in r['origin']:kind='angular'
        else:kind='direct'
        g=int(cfg.get('grid',16) or 0);ang=int(cfg.get('angles') or 5);p=int(cfg.get('panels') or 27)
        if kind!='angular':g=max(12,g)
        g=max(0,min(26,g));ang=max(3,min(7,ang));p=max(18,min(64,p))
        cfg2=dict(algorithm='guided-single-1',target=[1,1],test=kind,grid=g,angles=ang,panels=p,
                  depth=max(7,min(12,int(cfg.get('depth') or 9))),budget=max(75,min(220,int(cfg.get('budget') or 100))),
                  sub=max(6,min(12,int(cfg.get('sub') or 8))))
        priority=e['count']*(1.+.22*int(r['c'])+.16/(1+(r.get('nodes') or 0)))
        todo.append((-priority,tuple(e['b']),cfg2))
    return sorted(todo,key=lambda t:(t[0],t[1]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path);p.add_argument('inputs',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--shard',type=int,nargs=2,default=(0,1));p.add_argument('--limit',type=int);p.add_argument('--start',type=int,default=0)
    o=p.parse_args();todo=proposals(json.loads(o.inputs.read_text(encoding='utf8')))
    if o.limit:todo=todo[:o.limit]
    raw=native_roots(o.native,20,79);collars=defaultdict(list)
    for s in (root/'collar_combined2.jsonl').read_text().splitlines():
        row=json.loads(s)
        for n in range(row['N'][0],row['N'][1]+1):collars[n].append((*row['Y'],row['exponent']))
    for group in collars.values():group.sort()
    libs={k:hashlib.sha256((root/'baseline'/k).read_bytes()).hexdigest() for k in
          (os.environ['TZ_TAG_LIBRARY'],os.environ['TZ_SCALAR_LIBRARY'],'midtrace.dll','angulartrace.dll','variance_trace.dll')}
    o.output.parent.mkdir(parents=True,exist_ok=True)
    seen={}
    if o.output.exists():
        for s in o.output.read_text().splitlines():
            row=json.loads(s);seen[row['index']]=(row['root'],row['settings'])
    counts=Counter()
    with o.output.open('a') as out:
        for i in range(o.shard[0],len(todo),o.shard[1]):
            if i<o.start:continue
            _,b,cfg=todo[i];cfg['libraries']=libs
            if i in seen:
                if seen[i]!=(list(b),cfg):raise ValueError('changed input')
                continue
            start=monotonic();row=calculation(b,cfg,raw,collars)
            row.update(root=b,band=b[:2],index=i,settings=cfg,seconds=monotonic()-start)
            print(json.dumps(row),file=out,flush=True);counts.update(row['methods'])
    print(json.dumps(dict(candidates=len(todo),shard=o.shard,exclusions=dict(counts))),flush=True)


if __name__=='__main__':
    main()
