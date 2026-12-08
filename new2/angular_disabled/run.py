#!/usr/bin/env python3
"""Replay every original angular rule with its angular call disabled.

The preceding original LP/trace enclosures and the other original methods
are retained. Every angular invocation returns failure without an exclusion.
No peak kernel is imported and no replacement integral is evaluated.
All remaining exclusions come from the retained original methods and the
already certified analytic Newton replacement. The original angular
native library is never loaded.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from types import ModuleType
import argparse,json,os,sys,time,hashlib
HERE=Path(__file__).resolve().parent
P=argparse.ArgumentParser();P.add_argument('--runtime',type=Path,default=HERE/'runtime');P.add_argument('--index',type=int,nargs='*');P.add_argument('--shard',type=int,nargs=2,default=(0,1));P.add_argument('--output',type=Path,required=True);P.add_argument('--budget',type=int,default=150);P.add_argument('--depth',type=int,default=16);P.add_argument('--verbose',action='store_true');args=P.parse_args()
WORK=args.runtime.resolve();BASE=HERE.parents[1]
sys.path[:0]=[str(HERE),str(WORK),str(HERE/'python_deps')]
os.environ['TZ_TAG_LIBRARY']='tag_contact2.dll';os.environ['TZ_SCALAR_LIBRARY']='scalar_fast.dll'
# Maintain the already certified preceding replacement of both Newton rules.
import importlib.util
spec=importlib.util.spec_from_file_location('fixed_collar_gap',HERE/'collar_gap.py')
CG=importlib.util.module_from_spec(spec);spec.loader.exec_module(CG)
def rational(v):
    if hasattr(v,'item'):v=v.item()
    if hasattr(v,'as_integer_ratio'):
        a,b=v.as_integer_ratio();return F(int(a),int(b))
    return F(v)
def newton(N,a,s,x=None,**_):
    nr,ar,sr=[CG.I(rational(q.l),rational(q.h)) for q in (N,a,s)]
    xr=None if x is None else CG.I(rational(x.l),rational(x.h))
    ok,why,margin=CG.test(nr,ar,sr,1-ar,x=xr)
    return ok,dict(method=why,margin=None if margin is None else str(margin))
for name in ('newton_collar','hurwitz_radial'):
    shim=ModuleType(name);shim.test=newton;sys.modules[name]=shim
import oldjoint
calls=[];cache={}
def angular_replacement(n,m,al,ah,sl,sh,xl,xh,*other):
    # The original ABI has five auxiliary LP bounds, four subdivision
    # parameters and a one-element output node counter after these 8 bounds.
    if len(other)!=10:raise ValueError(('unexpected angular ABI',len(other)))
    z=other[-1]
    raw=[int(n),int(m),rational(al),rational(ah),rational(sl),rational(sh),rational(xl),rational(xh)]
    key=tuple(raw)
    if key in cache:
        ans=cache[key];z[0]=0;return int(ans['passed'])
    detail=dict(box=list(map(str,raw)),ignored_auxiliary=[str(rational(q)) for q in other[:5]],passed=False)
    calls.append(detail);cache[key]=detail;z[0]=0
    return 0
oldjoint.test.angular=angular_replacement
oldjoint.test.angular_module=None
from adaptive_v2 import result
from angular_bridge import calculation as angular_calculation
from guided_recheck import calculation as guided
from wave_proof import close_one
from interval_roots import native_roots
from outward import I
from replay_named_rules import contained

START_MANIFEST_SHA=hashlib.sha256((HERE/'manifest.json').read_bytes()).hexdigest()
START_WRAPPER_SHA=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def main():
    manifest=json.loads((HERE/'manifest.json').read_text())
    for rel,digest in manifest['files'].items():
        assert hashlib.sha256((HERE/rel).read_bytes()).hexdigest()==digest,('frozen source changed',rel)
    records=json.loads((HERE/'inputs.json').read_text())
    assert len(records)==447 and len({r['id'] for r in records})==447
    raw=native_roots(WORK/'slabs_duhamel_1_1_80_3',20,79);collars=defaultdict(list)
    for row in map(json.loads,(WORK/'collar_combined2.jsonl').read_text().splitlines()):
        for N in range(row['N'][0],row['N'][1]+1):collars[N].append((*row['Y'],row['exponent']))
    for v in collars.values():v.sort()
    args.output.parent.mkdir(exist_ok=True,parents=True)
    jobs=range(args.shard[0],len(records),args.shard[1]) if args.index is None else args.index
    for j in jobs:
        item=records[j];row=item['record'];calls.clear();cache.clear();tic=time.monotonic();cfg=row['settings'];root=row['root'];alg=cfg['algorithm']
        assert cfg['target']==[1,1]
        print(json.dumps(dict(start=j,id=item['id'],N=root[:2],algorithm=alg)),flush=True)
        if alg=='adaptive-proof-2':fresh=result(root,I(1),(1,1),raw,collars,cfg['depth'])
        elif alg=='guided-single-1':fresh=guided(root,cfg,raw,collars)
        elif alg=='angular-bridge-1':fresh=angular_calculation(root,cfg,raw,collars)
        elif alg=='integer-wave-1':fresh=close_one(root,I(1),(1,1),raw,collars,cfg['level'])
        else:raise ValueError(('unexpected original algorithm',alg))
        checks=[contained(v,row['pending']) for v in fresh['pending']]
        assert 'angular integral' not in fresh['methods']
        out=dict(index=j,id=item['id'],passed=all(checks),root=root,settings=cfg,old_pending=row['pending'],fresh=fresh,containment=checks,replacement_calls=list(calls),seconds=time.monotonic()-tic,manifest_sha256=START_MANIFEST_SHA,wrapper_sha256=START_WRAPPER_SHA,new_peak_imported=False)
        with args.output.open('a') as f:f.write(json.dumps(out)+'\n')
        print(json.dumps(dict(index=j,passed=out['passed'],seconds=out['seconds'],fresh_pending=len(fresh['pending']),calls=len(calls),accepted_calls=sum(c['passed'] for c in calls),methods=fresh['methods'])),flush=True)
if __name__=='__main__':main()
