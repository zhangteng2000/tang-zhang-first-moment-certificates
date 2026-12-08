"""Check record provenance, closed-box containment, and all new Newton acceptances.

This standard-library check complements replay_rules.py. Native exclusions
are recomputed by replay_rules.py, not inferred from a positive JSON flag.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json
from collar_gap import I,test
HERE=Path(__file__).resolve().parent

def canonical(r):return json.dumps(r,sort_keys=True,separators=(',',':'))
def digest(b):return hashlib.sha256(b).hexdigest()

def contained(v,holes):
    for N in range(v[0],v[1]+1):
        cells=[list(map(F,q[2:])) for q in holes if q[0]<=N<=q[1]]
        def axis(boxes,j):
            if not boxes:return False
            if j==6:return True
            low,high=map(F,v[2+j:4+j]);edges={low,high}
            for b in boxes:
                edges.update(t for t in b[j:j+2] if low<=t<=high)
            edges=sorted(edges);probes=edges+[(a+b)/2 for a,b in zip(edges,edges[1:])]
            return all(axis([b for b in boxes if b[j]<=t<=b[j+1]],j+2) for t in probes)
        if not axis(cells,0):return False
    return True

def lookup(obj,pointer):
    for word in pointer.strip('/').split('/'):
        obj=obj[int(word)] if isinstance(obj,list) else obj[word]
    return obj

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proof',type=Path,help='Original supplement/proof, to verify embedded DAG provenance')
    p.add_argument('--results',type=Path,nargs='+',default=[HERE/'results.json'])
    args=p.parse_args()
    if not __debug__:raise RuntimeError('Do not disable assertions with python -O')
    inputs=json.loads((HERE/'inputs.json').read_text());rows=[];cache={}
    for file in args.results:
        data=file.read_text()
        rows.extend(json.loads(data) if data.lstrip().startswith('[') else [json.loads(l) for l in data.splitlines() if l.strip()])
    assert len(inputs)==161
    assert len(rows)==len(inputs) and {r['index'] for r in rows}==set(range(len(inputs)))
    source_sha=digest((HERE/'collar_gap.py').read_bytes())
    total_calls=accepted=old_count=new_count=0
    for row in rows:
        item=inputs[row['index']];old=item['record'];fresh=row['fresh']
        assert item['record_sha256']==digest(canonical(old).encode())==row['record_sha256']
        assert row['root']==old['root'] and row['settings']==old['settings']
        assert row['old_pending']==old['pending']
        assert row['source_sha256']==source_sha
        assert row['passed'] and fresh['certified']==bool(not fresh['pending'])
        assert all(contained(v,old['pending']) for v in fresh['pending'])
        assert not any(fresh['methods'].get(k,0) for k in ('half-plane jet','Newton collar','third Newton estimate'))
        old_count+=len(old['pending']);new_count+=len(fresh['pending'])
        for c in row['replacement_calls']:
            total_calls+=1
            if not c['passed']:continue
            N,a,s=[I(*map(F,c[k])) for k in ('N','a','s')]
            x=None if c['x'] is None else I(*map(F,c['x']))
            ok,method,margin=test(N,a,s,1-a,x=x)
            assert ok and method==c['method'] and (None if margin is None else str(margin))==c['margin']
            accepted+=1
        if args.proof:
            for u in item['used']:
                name=u['ledger_file']
                if name not in cache:
                    b=(args.proof/name).read_bytes();cache[name]=(digest(b),json.loads(b))
                sha,obj=cache[name]
                assert sha==u['ledger_sha256']
                embedded=lookup(obj['primitive_rules'][u['rule_index']],u['record_path'])
                assert embedded==old
    print(json.dumps(dict(records=len(rows),all_closed_containment_checks=True,
        replacement_calls=total_calls,new_newton_acceptances_recomputed=accepted,
        old_pending=old_count,fresh_pending=new_count,original_DAG_files_checked=len(cache)),indent=2))

if __name__=='__main__':main()
