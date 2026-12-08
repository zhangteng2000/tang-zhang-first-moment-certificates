#!/usr/bin/env python3
"""Refine only the additional closed residuals of the frozen no-angular replay.

This second stage uses the same retained native primitives with angular
permanently disabled. Every output is bound to the exact first-stage JSON row
and to the frozen base manifest. It never uses the new peak integral.
"""
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,hashlib,json,sys,time,runpy
HERE=Path(__file__).resolve().parent
P=argparse.ArgumentParser();P.add_argument('--depth',type=int,default=3);P.add_argument('--rounds',type=int,default=2);P.add_argument('--workers',type=int,default=4);P.add_argument('--index',type=int,nargs='*');P.add_argument('--output',type=Path,required=True);A=P.parse_args()
BASE_SHA=hashlib.sha256((HERE/'manifest.json').read_bytes()).hexdigest()
SELF_SHA=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
manifest=json.loads((HERE/'manifest.json').read_text())
for rel,digest in manifest['files'].items():
    assert hashlib.sha256((HERE/rel).read_bytes()).hexdigest()==digest,('frozen base changed',rel)
oldargv=sys.argv;sys.argv=[str(HERE/'run.py'),'--output',str(HERE/'unused.jsonl')]
NS=runpy.run_path(str(HERE/'run.py'));sys.argv=oldargv
raw=NS['native_roots'](HERE/'runtime/slabs_duhamel_1_1_80_3',20,79)
from collections import defaultdict
collars=defaultdict(list)
for row in map(json.loads,(HERE/'runtime/collar_combined2.jsonl').read_text().splitlines()):
    for N in range(row['N'][0],row['N'][1]+1):collars[N].append((*row['Y'],row['exponent']))
for v in collars.values():v.sort()

def canonical(r):return hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def refine(r):
    tic=time.monotonic();pending=r['fresh']['pending'];holes=r['old_pending'];stages=[];counts=Counter();nodes=0;NS['calls'].clear();NS['cache'].clear()
    for stage in range(A.rounds):
        keep=[];jobs=[]
        for b in pending:
            if NS['contained'](b,holes):keep.append(b)
            else:jobs.append(b)
        if not jobs:break
        details=[]
        for b in jobs:
            ans=NS['result'](b,NS['I'](1),(1,1),raw,collars,A.depth)
            assert 'angular integral' not in ans['methods']
            nodes+=ans['nodes'];counts.update(ans['methods']);keep.extend(ans['pending'])
            details.append(dict(root=b,fresh=ans))
        pending=list({tuple(b):b for b in keep}.values());stages.append(details)
    checks=[NS['contained'](b,holes) for b in pending]
    return dict(index=r['index'],id=r['id'],passed=all(checks),base_result_sha256=canonical(r),base_manifest_sha256=BASE_SHA,refiner_sha256=SELF_SHA,depth=A.depth,rounds=A.rounds,stages=stages,pending=pending,containment=checks,methods=dict(counts),nodes=nodes,disabled_calls=len(NS['calls']),seconds=time.monotonic()-tic,new_peak_imported=False)

def main():
    rows=[json.loads(l) for p in sorted(HERE.glob('results_*.jsonl')) for l in p.open()]
    wanted=[r for r in rows if not r['passed'] and (A.index is None or r['index'] in A.index)]
    seen=set()
    if A.output.exists():
        saved=[json.loads(l) for l in A.output.open()];seen={r['index'] for r in saved};assert all(r['refiner_sha256']==SELF_SHA and r['base_manifest_sha256']==BASE_SHA for r in saved)
    wanted=[r for r in wanted if r['index'] not in seen]
    print(json.dumps(dict(jobs=len(wanted),base_completed=len(rows),depth=A.depth,rounds=A.rounds)),flush=True)
    with ProcessPoolExecutor(max_workers=A.workers) as pool, A.output.open('a') as f:
        futures=[pool.submit(refine,r) for r in wanted]
        for future in as_completed(futures):
            z=future.result();f.write(json.dumps(z)+'\n');f.flush();print(json.dumps({k:v for k,v in z.items() if k not in ('stages','pending','containment')}|dict(pending=len(z['pending']))),flush=True)
if __name__=='__main__':main()
