"""Recheck several supplied fixed-degree calls at once by covering their parameter intervals."""
import argparse,hashlib,json,subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from fractions import Fraction
from pathlib import Path
from time import monotonic
from upstream_grid_replay import root,jobs
def fingerprint(job):return hashlib.sha256(json.dumps(job,separators=(',',':')).encode()).hexdigest()
def index(job):
    n,g,cell,prog,args=job
    return 2 if g=='b' or prog in ('angleK80','angleKa80','angerestr') else 6
def prepare(js):
    first=js[0];ix=index(first);args=list(first[-1]);prog=first[-2]
    if ix==2:
        args[ix:ix+2]=[min(j[-1][ix] for j in js),max(j[-1][ix+1] for j in js)]
        assert all(args[ix]<=j[0]<=args[ix+1] for j in js)
    else:
        args[ix:ix+2]=[max((j[-1][ix] for j in js),key=Fraction),min((j[-1][ix+1] for j in js),key=Fraction)]
        assert all(Fraction(args[ix+1])**2*j[0]<=1<=Fraction(args[ix])**2*j[0] for j in js)
    assert all(j[-2]==prog and index(j)==ix and (j[-1][:ix]+j[-1][ix+2:])==(args[:ix]+args[ix+2:]) for j in js)
    return prog,args
def already(file):
    out=set()
    if file.is_file():
        for line in file.read_text().splitlines():
            if line.endswith('}'):
                row=json.loads(line)
                if row['closed']:out.update(row.get('keys',[row.get('key')]))
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('dest',type=Path);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--limit',type=int);p.add_argument('--split',action='store_true');o=p.parse_args()
    from grid_binaries import prepare_grid_binaries
    executable_dir=prepare_grid_binaries(root)
    fixed=root/'upstream_fixed_replay.jsonl';source=root/'upstream_checked'/'sources'/'cutoff-91'
    alljobs=list(jobs('fixed',range(80,90),source));done=already(fixed)|already(o.dest)
    by=defaultdict(list)
    for job in alljobs:
        if fingerprint(job) in done:continue
        n,g,c,prog,args=job;ix=index(job);by[(g,tuple(c),prog,tuple(args[:ix]+args[ix+2:]))].append(job)
    groups=sorted(by.values(),key=lambda js:(-len(js),js[0][1],js[0][2]))
    if o.limit:groups=groups[:o.limit]
    def run(js):
        prog,args=prepare(js);t=monotonic()
        cmd=[str(executable_dir/(prog+'.exe')),*map(str,args)]
        proc=subprocess.run(cmd,capture_output=True,text=True);last=proc.stdout.strip().splitlines()[-1:] or ['']
        yes=proc.returncode==0 and not proc.stderr.strip() and last[0].endswith(('open=0','open 0'))
        return dict(closed=yes,keys=[fingerprint(j) for j in js],N=[j[0] for j in js],
                    program=prog,args=args,last=last[0],seconds=monotonic()-t)
    with ThreadPoolExecutor(max_workers=o.workers) as pool, o.dest.open('a') as out:
        futures={pool.submit(run,g):g for g in groups}
        while futures:
            f=next(as_completed(futures));js=futures.pop(f);row=f.result()
            out.write(json.dumps(row)+'\n');out.flush()
            if not row['closed'] and o.split and len(js)>1:
                cut=len(js)//2
                for part in (js[:cut],js[cut:]):futures[pool.submit(run,part)]=part
    total=len({fingerprint(j) for j in alljobs}&(already(fixed)|already(o.dest)))
    print('fixed cells with interval replays',total,'of',len(alljobs),flush=True)
