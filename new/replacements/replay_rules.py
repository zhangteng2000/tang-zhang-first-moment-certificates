"""Replay all Newton and half-plane DAG rules using one exact-rational replacement.

The original native kernels and the original subdivisions are retained.
Both the former Newton and half-plane calls use the analytic criterion.
Every fresh unresolved closed box must lie in the recorded unresolved
closed-box union, so all subsequent DAG rules remain valid unchanged.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from types import ModuleType
import argparse, json, os, sys, time, hashlib

HERE=Path(__file__).resolve().parent
_early=argparse.ArgumentParser(add_help=False)
_early.add_argument('--runtime',type=Path,required=True)
_known,_=_early.parse_known_args()
WORK=_known.runtime.resolve()
RESEARCH=HERE
sys.path[:0]=[str(WORK),str(RESEARCH)]
os.environ['TZ_TAG_LIBRARY']='tag_contact2.dll'
os.environ['TZ_SCALAR_LIBRARY']='scalar_fast.dll'
from collar_gap import I as RI, test as exact_test

def fraction(v):
    if hasattr(v,'item'):v=v.item()
    if hasattr(v,'as_integer_ratio'):
        a,b=v.as_integer_ratio();return F(int(a),int(b))
    return F(v)

def interval(v):
    return RI(fraction(v.l),fraction(v.h))

calls=[]
def replacement(N,a,s,x=None,**_):
    nr,ar,sr=map(interval,(N,a,s))
    xr=None if x is None else interval(x)
    delta=1-ar
    passed,method,margin=exact_test(nr,ar,sr,delta,x=xr)
    calls.append(dict(N=[str(nr.l),str(nr.h)],a=[str(ar.l),str(ar.h)],
        s=[str(sr.l),str(sr.h)],x=None if xr is None else [str(xr.l),str(xr.h)],
        passed=bool(passed),method=method,margin=None if margin is None else str(margin)))
    return passed,dict(method=method,margin=None if margin is None else str(margin))

# Inject the replacement before adaptive_v2 can import the old jet module.
shim=ModuleType('hurwitz_radial')
shim.test=replacement
sys.modules['hurwitz_radial']=shim
newton_shim=ModuleType('newton_collar')
newton_shim.test=replacement
sys.modules['newton_collar']=newton_shim
from adaptive_v2 import result
from guided_recheck import calculation as guided
from interval_roots import native_roots
from outward import I

def contained(v,holes):
    """Containment in a finite union of closed boxes, including all faces."""
    for degree in range(v[0],v[1]+1):
        cells=[list(map(F,q[2:])) for q in holes if q[0]<=degree<=q[1]]
        def axis(boxes,start):
            if not boxes:return False
            if start==6:return True
            low,high=map(F,v[2+start:4+start])
            edges={low,high}
            for b in boxes:
                edges.update(t for t in b[start:start+2] if low<=t<=high)
            edges=sorted(edges)
            samples=edges+[(l+h)/2 for l,h in zip(edges,edges[1:])]
            return all(axis([q for q in boxes if q[start]<=t<=q[start+1]],start+2) for t in samples)
        if not axis(cells,0):return False
    return True

def main():
    p=argparse.ArgumentParser();p.add_argument('--runtime',type=Path,required=True);p.add_argument('--index',type=int,nargs='*')
    p.add_argument('--shard',type=int,nargs=2,default=(0,1));p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    records=json.loads((HERE/'inputs.json').read_text())
    raw=native_roots(WORK/'slabs_duhamel_1_1_80_3',20,79)
    collars=defaultdict(list)
    for line in (WORK/'collar_combined2.jsonl').read_text().splitlines():
        row=json.loads(line)
        for N in range(row['N'][0],row['N'][1]+1):collars[N].append((*row['Y'],row['exponent']))
    for v in collars.values():v.sort()
    args.output.parent.mkdir(exist_ok=True,parents=True)
    for j in (range(args.shard[0],len(records),args.shard[1]) if args.index is None else args.index):
        item=records[j];row=item['record'];calls.clear();tic=time.monotonic()
        print(json.dumps(dict(start=j,N=row['root'][0],old_pending=len(row['pending']))),flush=True)
        if row['settings']['algorithm']=='adaptive-proof-2':
            fresh=result(row['root'],I(1),(1,1),raw,collars,row['settings']['depth'])
        elif row['settings']['algorithm']=='guided-single-1':
            fresh=guided(row['root'],row['settings'],raw,collars)
        else:raise ValueError(('unsupported algorithm',row['settings']))
        normalized={}
        for k,v in fresh['methods'].items():
            if k in ('half-plane jet','Newton collar','third Newton estimate','combined Newton defect'):k='analytic Newton gap'
            normalized[k]=normalized.get(k,0)+v
        fresh['methods']=normalized
        checks=[contained(v,row['pending']) for v in fresh['pending']]
        passed=all(checks)
        out=dict(index=j,used=item['used'],root=row['root'],settings=row['settings'],
            seconds=time.monotonic()-tic,replacement='analytic Newton gap criterion',
            passed=passed,record_sha256=item['record_sha256'],old_pending=row['pending'],fresh=fresh,containment=checks,
            replacement_calls=list(calls),source_sha256=hashlib.sha256((RESEARCH/'collar_gap.py').read_bytes()).hexdigest())
        with args.output.open('a') as f:f.write(json.dumps(out)+'\n')
        print(json.dumps(dict(index=j,passed=passed,seconds=out['seconds'],fresh_pending=len(fresh['pending']),
            calls=len(calls),accepted_calls=sum(c['passed'] for c in calls),methods=fresh['methods'])),flush=True)

if __name__=='__main__':main()
