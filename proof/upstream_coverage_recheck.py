"""Validate each high-degree grid, its integer union, and actually repeated fixed calls."""
import argparse
import ast
from collections import Counter,defaultdict
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
from upstream_grid_replay import jobs
from upstream_grouped_replay import fingerprint,prepare

R=Path(__file__).resolve().parent
def lines(p):
    if not p.exists():return []
    return [json.loads(s) for s in p.read_text(encoding='utf-8-sig').splitlines() if s.endswith('}')]
def edge_lists(file):
    found={}
    for node in ast.walk(ast.parse(file.read_text(encoding='utf-8-sig'))):
        if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('a','y','m') and isinstance(node.value,ast.List):
            vals=tuple(F(str(ast.literal_eval(e))) for e in node.value.elts)
            assert all(x<y for x,y in zip(vals,vals[1:]))
            found[node.targets[0].id]=vals
    assert set(found)=={'a','y','m'}
    return found
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--strict-fixed',action='store_true');o=p.parse_args()
    src=R/'upstream_checked'/'sources';mid={(i,j) for i in range(15,61) for j in range(31) if i*j<1024}
    bnd={(i,j,k) for i in range(6) for j in range(15) for k in range(10)}
    ranges=defaultdict(list);counts={};ref=None
    for cut in (91,94,96,101,126,151,201):
        d=src/f'cutoff-{cut}';coords=edge_lists(d/'replay.py')
        if cut<201:
            if ref is None:ref=coords
            else:assert coords==ref
        else:assert coords['a'][0]==F(9,10)
        tables=[]
        for tag,expected,j in (('middle',mid,2),('boundary',bnd,3)):
            rows=json.loads((d/(tag+'.json')).read_text())
            expected=expected if cut!=201 or tag!='middle' else {k for k in expected if k[0]<58}
            assert {tuple(r[:j]) for r in rows}==expected and len(rows)==len(expected)
            for row in rows:
                if cut==201:l,h=200,250
                elif cut==151:l,h=150,200
                else:l,h=row[-2:];assert type(l)is int and type(h)is int and 80<=l<=h<=150
                if cut!=201:ranges[tag,tuple(row[:j])].append((l,h))
            tables.append(len(rows))
        counts[cut]=tables
    union={}
    for n in range(90,201):
        assert all(any(a<=n<=b for a,b in ranges['middle',k]) for k in mid)
        assert all(any(a<=n<=b for a,b in ranges['boundary',k]) for k in bnd)
    union['degree_parameters']=list(range(90,201));union['middle_sections']=len(mid)*111;union['boundary_sections']=len(bnd)*111
    source=src/'cutoff-91'
    expected_base={fingerprint(j):j for j in jobs('base',[],source)}
    expected_fixed={fingerprint(j):j for j in jobs('fixed',range(80,90),source)}
    assert len(expected_base)==2137 and len(expected_fixed)==1780
    def validate(row,j):
        n,g,k,exe,args=j
        assert row['degree']==n and row['grid']==g and row['cell']==k and row['program']==exe and row['args']==args
        assert row['closed'] and row['last'].endswith(('open 0','open=0'))
    seen=set()
    for r in lines(R/'upstream_base_replay.jsonl'):
        key=r['key'];assert key not in seen;validate(r,expected_base[key]);seen.add(key)
    assert seen==expected_base.keys()
    fixed=set();grouped=set()
    for path in sorted(R.glob('upstream_fixed*.jsonl')):
        for r in lines(path):
            key=r['key'];validate(r,expected_fixed[key]);fixed.add(key)
    for path in sorted(R.glob('upstream_grouped*.jsonl')):
        for r in lines(path):
            if not r['closed']:continue
            group=[expected_fixed[k] for k in r['keys']]
            assert r['N']==[j[0] for j in group]
            assert (r['program'],r['args'])==prepare(group) and r['last'].endswith(('open 0','open=0'))
            grouped.update(r['keys'])
    for log,original in [('upstream_dom_independent.log','dom25.log'),('upstream_gauss_independent.log','smallG.log')]:
        assert (R/log).read_text().splitlines()==(source/original).read_text().splitlines()
    degrees=Counter(expected_fixed[k][0] for k in fixed|grouped)
    output=dict(raw_grids=counts,degree_grid_union=union,base_actual_replays=len(seen),base_required=len(expected_base),
                new_fixed_singletons=len(fixed),with_grouped=len(fixed|grouped),fixed_required=len(expected_fixed),fixed_by_degree=dict(sorted(degrees.items())),
                auxiliary_logs_exact=True)
    j=json.dumps(output)
    if o.out:o.out.write_text(j+'\n',encoding='utf8')
    print(j,flush=True)
    if o.strict_fixed and len(fixed|grouped)!=len(expected_fixed):raise SystemExit(2)
if __name__=='__main__':main()
