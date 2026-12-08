"""Reprove historical nodes with several frozen arithmetic rules and existing child proofs."""
import argparse
from collections import Counter,defaultdict
import json
from pathlib import Path

from coverage_geometry import condensed,intersection,resolve
from coverage_witness import record_map
from ledger_profile import modern,profile
from outward import I
from verify_cover_dag import check

ROOT=Path(__file__).resolve().parent


def build(n,native,original,records,budget):
    check(original,native)
    underlying={};buckets=defaultdict(set)
    for (u,h),entry in records.items():
        if not u[0]<=n<=u[1] or len(entry['row']['root'])!=8 or not modern(entry['row']):continue
        p=(n,n,*u[2:])
        ch=condensed((n,n,*v[2:]) for v in h if v[0]<=n<=v[1])
        key=p,ch
        if p in ch or key in underlying:continue
        underlying[key]=dict(parent=u,holes=h,origin=entry['source'],record=entry['row'])
        for j in range(int(128*p[2]),int(128*p[3])+1):buckets[j].add(key)
    # A condensed residual can be wider than an individual recorded child.
    # Retain the actual child geometry on graph edges, even when searching
    # with overlapping integer ranges narrowed to this single degree.
    old=original['nodes'];old_rules=original['primitive_rules'];rebuilt={}
    nodes=[];rules=[];rule_index={};known_nodes={};changes=Counter()
    def record(key,rule):
        if key not in rule_index:
            rule_index[key]=len(rules);rules.append(rule)
        return rule_index[key]
    def node(box,rid,children):
        key=tuple(box),rid,tuple(sorted(set(children)))
        if key not in known_nodes:
            known_nodes[key]=len(nodes);nodes.append([list(box),rid,list(key[2])])
        return known_nodes[key]
    def candidates(box):
        pool=set()
        for j in range(int(128*box[2]),int(128*box[3])+1):pool.update(buckets[j])
        return sorted((r for r in pool if intersection(box,r[0]) is not None),
                      key=lambda r:(len(r[1]),r[0],r[1]))
    def visit(i):
        if i in rebuilt:return rebuilt[i]
        b,source_id,old_children=old[i];rule=old_rules[source_id]
        root=(n,n,*b);result=None
        if not modern(rule['record']):
            families=candidates(root)
            childmap={(n,n,*old[k][0]):k for k in old_children}
            # First try to eliminate the whole box independently. Next permit
            # only leaves lying inside already justified original children.
            for permitted in ((),tuple(sorted(childmap))) if childmap else ((),):
                proof={}
                rest,_,_=resolve(root,families,budget,proof=proof,proven_boxes=permitted)
                if rest:continue
                used={}
                def emit(box):
                    if box in used:return used[box]
                    active,children=proof[box]
                    if active is None:
                        ans=visit(childmap[children[0]])
                    else:
                        linked=[emit(c) for c in children]
                        rid=record(('fresh',active),underlying[active])
                        ans=node(box[2:],rid,linked)
                    used[box]=ans
                    return ans
                result=emit(root)
                changes['using_children' if permitted else 'fully_new']+=1
                break
        if result is None:
            linked=[visit(j) for j in old_children]
            rid=record(('source',source_id),rule)
            result=node(b,rid,linked)
        rebuilt[i]=result
        return result
    roots=[visit(k) if k is not None else None for k in original['rectangles']]
    out=dict(version=2,N=n,target=[1,1],native_sha256=original['native_sha256'],rectangles=roots,
             primitive_rules=rules,nodes=nodes,rectangle_modes=original.get('rectangle_modes',['unspecified']*len(roots)))
    stats=check(out,native)
    classification=profile(out,'geometry_fused')
    out['rectangle_evidence']=classification['rectangle_evidence']
    return out,dict(**stats,**classification,changes=dict(changes))


def main():
    ps=argparse.ArgumentParser(description=__doc__)
    ps.add_argument('output',type=Path);ps.add_argument('--dirs',type=Path,nargs='+',required=True)
    ps.add_argument('--degrees',type=int,nargs='+',required=True);ps.add_argument('--budget',type=int,default=32)
    opt=ps.parse_args();opt.output.mkdir(exist_ok=True,parents=True)
    native=ROOT/'slabs_duhamel_1_1_80_3'
    records=record_map(opt.dirs,(min(opt.degrees),max(opt.degrees)),[1,1],I(1))
    for n in opt.degrees:
        paths=[ROOT/d/f'{n}.json' for d in ('geometry_supported','geometry_combined','geometry_dags')]
        source=next((p for p in paths if p.is_file()),None)
        if source is None:continue
        result,stats=build(n,native,json.loads(source.read_text(encoding='utf8')),records,opt.budget)
        name=opt.output/f'{n}.json';tmp=name.with_suffix('.building')
        tmp.write_text(json.dumps(result,allow_nan=False,separators=(',',':'))+'\n',encoding='utf8')
        tmp.replace(name);print(json.dumps(stats),flush=True)


if __name__=='__main__':main()
