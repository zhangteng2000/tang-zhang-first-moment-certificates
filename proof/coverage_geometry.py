"""Intersect all independently proved exclusions on closed real boxes and integer degrees."""
import argparse,json
from collections import defaultdict
from pathlib import Path
from audit_tag_tree import key,contained
from interval_roots import native_roots,partition
from outward import I

AXES=(0,2,4,6)

def intersection(v,u):
    r=(max(v[0],u[0]),min(v[1],u[1]),max(v[2],u[2]),min(v[3],u[3]),max(v[4],u[4]),min(v[5],u[5]),max(v[6],u[6]),min(v[7],u[7]))
    return r if all(r[j]<=r[j+1] for j in AXES) else None

def frac(v,base):
    q=(v[1]-v[0]+1)/(base[1]-base[0]+1)
    for j in (2,4,6):
        if base[j+1]>base[j]:q*=max(0.,v[j+1]-v[j])/(base[j+1]-base[j])
    return min(1.,q)

def outside(box,cut):
    cell=list(box);out=[]
    for j in AXES:
        if cell[j]<cut[j]:
            part=cell.copy();part[j+1]=cut[j]-(1 if j==0 else 0)
            if part[j]<=part[j+1]:out.append(tuple(part))
            cell[j]=cut[j]
        if cut[j+1]<cell[j+1]:
            part=cell.copy();part[j]=cut[j+1]+(1 if j==0 else 0)
            if part[j]<=part[j+1]:out.append(tuple(part))
            cell[j+1]=cut[j+1]
    return out

def condensed(boxes):
    items=set(boxes)
    if len(items)<2:return tuple(items)
    last=-1
    while len(items)!=last:
        last=len(items)
        for j in AXES:
            li=defaultdict(list)
            for v in items:li[v[:j]+v[j+2:]].append(v[j:j+2])
            res=set()
            for rest,spans in li.items():
                spans.sort();l,h=spans[0]
                for L,H in spans[1:]:
                    if L<=h+(1 if j==0 else 0):h=max(h,H)
                    else:res.add(rest[:j]+(l,h)+rest[j:]);l,h=L,H
                res.add(rest[:j]+(l,h)+rest[j:])
            items=res
    return tuple(sorted(items))

def read_rules(dirs,band,s):
    graph=set();used=0
    for d in dirs:
        paths=d.glob('*.jsonl') if d.is_dir() else [d]
        for p in paths:
            if not p.exists():continue
            for l in p.read_text(encoding='utf-8-sig').splitlines():
                if not l.endswith('}'):continue
                r=json.loads(l)
                parent_band=tuple(r['band'])
                if parent_band[0]>band[1] or parent_band[1]<band[0]:continue
                k=r.get('settings',{}).get('target',[1,1])
                if not s.l<=k[0]/k[1]<=s.h:continue
                u=key(r['root'],parent_band,s);children=tuple(sorted(set(key(c,parent_band,s) for c in r['pending'])))
                if r['certified']!=bool(not children) or any(not contained(c,u) for c in children):
                    raise ValueError((str(p),r['index'],'record inconsistent'))
                used+=1
                if u not in children:graph.add((u,children))
    return sorted(graph,key=lambda z:(z[0][2],z[0][3],z[0][4])),used

def resolve(root,rules,budget,chosen=None,proof=None,proven_boxes=(),keep_incomplete=False):
    seen={};nodes=0;limited=0
    def visit(v,pool):
        nonlocal nodes,limited
        if v in seen:return seen[v]
        if proven_boxes:
            for known in proven_boxes:
                if contained(v,known):
                    if proof is not None:proof[v]=(None,(known,))
                    seen[v]=();return ()
        nodes+=1
        if nodes>budget:limited+=1;return (v,)
        current=[];covered=[];partial=[]
        for u,child in pool:
            part=intersection(v,u)
            if part is None:continue
            # A full-dimensional ancestor can intersect a later proof rule on a face.
            # That rule still has to be passed down when recursion reaches the face.
            current.append((u,child))
            inside=part==v
            if inside and not child:
                if chosen is not None:chosen.add((u,child))
                if proof is not None:proof[v]=((u,child),())
                seen[v]=();return ()
            weight=1. if inside else frac(part,v)
            if weight<=0 and not inside:continue
            holes=[]
            for h in child:
                if contained(part,h):break
                z=intersection(part,h)
                if z is not None:holes.append(z)
            else:
                holes=tuple(dict.fromkeys(holes))
                if inside and not holes:
                    if chosen is not None:chosen.add((u,child))
                    if proof is not None:proof[v]=((u,child),())
                    seen[v]=();return ()
                rem=sum(frac(h,v) for h in holes)
                if inside:
                    covered.append((min(1.,rem)+.0007*len(holes),len(holes),holes,(u,child)))
                elif weight>rem+1.e-12:
                    partial.append((1-weight+rem+.0007*(len(holes)+3),len(holes),part,holes,(u,child)))
        if not covered and not partial:seen[v]=(v,);return (v,)
        best=min(covered,default=None)
        piece=min(partial,default=None)
        if piece is not None and (best is None or piece[0]+.003<best[0]):
            rule=piece[4]
            if chosen is not None:chosen.add(rule)
            todo=outside(v,piece[2])+list(piece[3])
        else:
            rule=best[3]
            if chosen is not None:chosen.add(rule)
            todo=best[2]
        pending=set()
        for c in todo:
            if c==v:raise AssertionError(('nondecreasing cut',v))
            pending.update(visit(c,current))
        result=tuple(pending);seen[v]=result
        if proof is not None and (not result or keep_incomplete):proof[v]=(rule,tuple(sorted(set(todo))))
        return result
    ans=visit(root,rules)
    return condensed(ans),nodes,limited

def handle(source,dirs,band,s,output,budget,pending_path,target=None,selected=None):
    raw=native_roots(source,*band);roots=[key(v,band,s) for v in partition(raw,s)]
    rules,used=read_rules(dirs,band,s);by_a=defaultdict(list)
    for j,r in enumerate(roots):by_a[r[2:4]].append((j,r))
    cursor=0;active=[];nopen=0;all_leaves=set();totalnodes=0;caps=0;tot_fraction=0.
    if output:output.parent.mkdir(parents=True,exist_ok=True)
    handle=output.open('w') if output else None
    try:
        for (al,ah),entries in sorted(by_a.items()):
            while cursor<len(rules) and rules[cursor][0][2]<=ah:
                active.append(rules[cursor]);cursor+=1
            active=[row for row in active if row[0][3]>=al]
            for idx,r in entries:
                pool=[u for u in active if intersection(r,u[0]) is not None]
                native_parts=[]
                for n in range(band[0],band[1]+1):
                    for a,b,y,z in raw[n]:
                        item=intersection(r,(n,n,a,b,y,z,r[6],r[7]))
                        if item is not None:native_parts.append(item)
                native=condensed(native_parts)
                if r not in native:pool.append((r,native))
                chosen=set() if selected is not None else None
                pr,nodes,limited=resolve(r,pool,budget,chosen)
                if selected is not None and not pr:selected.update(chosen)
                nopen+=bool(pr);totalnodes+=nodes;caps+=limited;all_leaves.update(pr)
                tot_fraction+=min(1.,sum(frac(q,r) for q in pr))
                if handle:
                    if target is None:
                        if s.l!=1 or s.h!=1:raise ValueError('supply the rational target for a nonsharp transcript')
                        target=[1,1]
                    handle.write(json.dumps(dict(index=idx,root=list(r),pending=list(pr),band=band,settings={'target':target},certified=not pr,nodes=nodes,budget=limited))+'\n')
    finally:
        if handle:handle.close()
    result=dict(band=band,roots=len(roots),records=used,rules=len(rules),closed=len(roots)-nopen,open=nopen,leaves=len(all_leaves),nodes=totalnodes,budgeted=caps,mean_open_fraction=tot_fraction/len(roots) if roots else 0.)
    if pending_path:
        pending_path.parent.mkdir(parents=True,exist_ok=True)
        ordered=sorted(all_leaves,key=lambda v:(v[2],v[4],v[6],v[0]))
        pending_path.write_text(''.join(json.dumps(dict(index=i,pending=[list(v)]))+'\n' for i,v in enumerate(ordered)))
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('lo',type=int);p.add_argument('hi',type=int);p.add_argument('dirs',nargs='+',type=Path)
    p.add_argument('--target',nargs=2,type=int,default=[1,1]);p.add_argument('--budget',type=int,default=2200);p.add_argument('--output',type=Path);p.add_argument('--pending',type=Path)
    o=p.parse_args();s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1]
    print(json.dumps(handle(o.source,o.dirs,(o.lo,o.hi),s,o.output,o.budget,o.pending,o.target)),flush=True)
