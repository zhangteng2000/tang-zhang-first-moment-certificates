"""Resolve complete interval subtrees shared between independent parameter-cover runs."""
import argparse,json
from collections import defaultdict,Counter
from pathlib import Path
from interval_roots import native_roots,partition
from outward import I


def key(v,band,s):
    if len(v)==4:return tuple([*band,*v,-float(s.h),float(s.h)])
    return tuple(v[:8])

def contained(v,u):
    return all(u[j]<=v[j]<=v[j+1]<=u[j+1] for j in (0,2,4,6))

def load(root,band,s,dirs):
    nat=native_roots(root,*band);base=partition(nat,s)
    roots=[key(v,band,s) for v in base]
    graph=defaultdict(set);mal=[];files=0;records=0
    for dr in dirs:
        sources=list(dr.glob('*.jsonl')) if dr.is_dir() else [dr]
        for fn in sources:
            if not fn.exists():continue
            seen=set();used=False
            for i,line in enumerate(fn.read_text().splitlines()):
                if not line.endswith('}'):continue
                r=json.loads(line)
                if r['band']!=list(band):continue
                if 'target' in r.get('settings',{}):
                    nu,de=r['settings']['target']
                    if not s.l<=nu/de<=s.h:continue
                v=key(r['root'],band,s)
                if (r['index'],v) in seen:mal.append([str(fn),i,'duplicate'])
                seen.add((r['index'],v));used=True;records+=1
                ch=tuple(key(c,band,s) for c in r['pending'])
                if r['certified']!=bool(not ch):mal.append([str(fn),i,'status']);continue
                if any(not contained(c,v) for c in ch):mal.append([str(fn),i,'child outside parent']);continue
                graph[v].add(ch)
            files+=int(used)
    proved={v for v,paths in graph.items() if () in paths};old=-1
    while len(proved)>old:
        old=len(proved)
        proved.update(v for v,paths in graph.items() if v not in proved and any(all(q in proved for q in ch) for ch in paths))
    cache={}
    def descend(v,stack):
        if v in proved:return frozenset()
        if v in cache:return cache[v]
        if v in stack:return frozenset([v])
        opts=graph.get(v,set());child=stack|{v}
        paths=[frozenset().union(*(descend(r,child) for r in ch if r not in proved)) for ch in opts if v not in ch]
        if not paths:return frozenset([v])
        result=min(paths,key=lambda m:(len(m),sorted(m)))
        cache[v]=result;return result
    remain={r for r in roots if r not in proved}
    missing=frozenset().union(*(descend(v,set()) for v in remain))
    leaves=sorted(missing,key=lambda v:(v[2],v[4],v[6],v[0]))
    return dict(band=band,records=records,files=files,native_roots=len(roots),seen_roots=sum(v in graph for v in roots),
                closed_roots=len(roots)-len(remain),remaining_roots=len(remain),leaves=len(leaves),
                problems=mal,first=leaves[:1],last=leaves[-1:]),leaves


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('lo',type=int);p.add_argument('hi',type=int)
    p.add_argument('dirs',type=Path,nargs='+');p.add_argument('--pending',type=Path);p.add_argument('--target',nargs=2,type=int,default=[1,1])
    a=p.parse_args();n,d=a.target;s=I(1) if n==d else I(n)/d
    report,leaves=load(a.source,(a.lo,a.hi),s,a.dirs)
    print(json.dumps(report),flush=True)
    if a.pending:
        a.pending.parent.mkdir(parents=True,exist_ok=True)
        a.pending.write_text(''.join(json.dumps(dict(index=i,pending=[list(row)]))+'\n' for i,row in enumerate(leaves)))
    if report['problems']:raise SystemExit(2)
