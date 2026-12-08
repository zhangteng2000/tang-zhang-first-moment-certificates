"""Verify the sharp endpoint proof for one polynomial degree or all finite middle degrees."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent
NATIVE=ROOT/'slabs_duhamel_1_1_80_3'
os.environ['TZ_TAG_LIBRARY']='tag_contact2.dll'
os.environ['TZ_SCALAR_LIBRARY']='scalar_fast.dll'
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')

from release_runtime import RUNTIME_DIRS

def readlines(path):
    with path.open(encoding='utf-8-sig') as infile:
        for line in infile:
            if line.strip():yield json.loads(line)

def digest(path):
    m=hashlib.sha256()
    with path.open('rb') as infile:
        for data in iter(lambda:infile.read(1<<20),b''):m.update(data)
    return m.hexdigest()

def degrees(values,available=None):
    ns=sorted(set(values or available or range(21,81)))
    if min(ns)<21 or max(ns)>80:raise ValueError('Use the degree-specific programs in degrees/ for polynomial degrees outside 21..80.')
    return [n-1 for n in ns]

def integrity():
    base=ROOT.parent;manifest=base/'SHA256SUMS'
    if not manifest.exists():raise FileNotFoundError(manifest)
    rows=manifest.read_text(encoding='utf8').splitlines();seen=set()
    for row in rows:
        expected,name=row.split('  ',1);p=(base/name).resolve()
        if not p.is_relative_to(base) or name in seen or digest(p)!=expected:raise ValueError(('fingerprint',name))
        seen.add(name)
    print(json.dumps(dict(verified_files=len(seen))),flush=True)

def geometry(Ns,dir_name):
    from verify_cover_dag import check
    for N in Ns:
        obj=json.loads((ROOT/dir_name/f'{N}.json').read_text(encoding='utf8'))
        if obj['N']!=N or obj['target']!=[1,1] or any('record' not in r for r in obj['primitive_rules']):raise ValueError(('wrong ledger',N))
        print(json.dumps(check(obj,NATIVE)),flush=True)

def native(Ns):
    from verify_cover_dag import entries
    exe=ROOT/'baseline'/'replaySharp.exe'
    target=['1','1','80','3']
    directory=NATIVE
    env=os.environ.copy();env.update(TZ_GAPS='1',TZ_Y_DEPTH='6')
    if RUNTIME_DIRS:env['PATH']=os.pathsep.join(map(str,RUNTIME_DIRS))+os.pathsep+env.get('PATH','')
    with tempfile.TemporaryDirectory() as folder:
        for N in Ns:
            path=Path(folder)/f'{N}.txt'
            with path.open('w',encoding='ascii',newline='\n') as out:
                run=subprocess.run([str(exe),str(N),str(N),*target],stdout=out,stderr=subprocess.PIPE,env=env)
                if run.returncode not in (0,2) or run.stderr:raise RuntimeError((N,run.returncode,run.stderr))
                out.write(f'status={run.returncode}\n')
            fresh=entries(path);reference=entries(directory/f'{N}.txt')
            if sorted(fresh)!=sorted(reference):raise ValueError(('different native cover',N,len(fresh),len(reference)))
            print(json.dumps(dict(n=N+1,raw_rectangles=len(fresh),exact_match=True)),flush=True)

def parameters():
    from collections import defaultdict
    data=defaultdict(list)
    for row in readlines(ROOT/'collar_combined2.jsonl'):
        for n in range(row['N'][0],row['N'][1]+1):data[n].append((*row['Y'],row['exponent']))
    for c in data.values():c.sort()
    return data

def proof_version():
    from proof_fingerprint import fingerprint
    return fingerprint(ROOT,strict=os.environ.get('TZ_TAG_LIBRARY')=='tag_audit.dll')

def arithmetic(Ns,shard,outdir,index):
    from adaptive_v2 import result
    from outward import I
    from verify_cover_dag import entries
    from time import monotonic
    target=(1,1);s=I(1);collars=parameters();stamp=proof_version()
    outdir.mkdir(parents=True,exist_ok=True)
    for N in Ns:
        src=NATIVE/f'{N}.txt';tag=digest(src);rects=entries(src);raw={N:rects}
        name=f'n{N+1}-{shard[0]}of{shard[1]}.jsonl'
        logfile=outdir/name
        known={}
        if logfile.exists():
            for row in readlines(logfile):
                i=row['index']
                if (row['native_sha256']!=tag or row['version']!=stamp or row['n']!=N+1 or
                    not 0<=i<len(rects) or row['root']!=[N,N,*rects[i],-1.,1.] or
                    row['open']!=0 or i in known):raise ValueError(('changed saved calculation',logfile,i))
                known[i]=row
        wanted=[i for i in range(len(rects)) if i%shard[1]==shard[0] and (not index or index[0]<=i<=index[1])]
        for i in wanted:
            if i in known:continue
            v=(N,N,*rects[i],-1.,1.);pending=[v];calls=0;nodes=0;t0=monotonic();methods={}
            for depth in (4,6,8):
                todo=[]
                for box in pending:
                    rec=result(box,s,target,raw,collars,depth);calls+=1;nodes+=rec['nodes']
                    if rec['certified']!=bool(not rec['pending']):raise ValueError('inconsistent solver result')
                    for k,c in rec['methods'].items():methods[k]=methods.get(k,0)+c
                    todo.extend(rec['pending'])
                pending=todo
                if not pending:break
            if pending:raise RuntimeError(('unresolved region',N+1,i,pending))
            row=dict(n=N+1,index=i,root=v,open=0,nodes=nodes,methods=methods,calls=calls,
                     native_sha256=tag,version=stamp,seconds=monotonic()-t0)
            with logfile.open('a',encoding='utf8') as out:out.write(json.dumps(row)+'\n')
            known[i]=row
        if not set(wanted)<=known.keys():raise RuntimeError('missing input')
        print(json.dumps(dict(n=N+1,requested=len(wanted),rechecked=len(wanted),shard=shard,open=0)),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['integrity','geometry','native','collars','arithmetic','arithmetic-strict','certificates','local'])
    p.add_argument('--degree',type=int,nargs='+',metavar='n')
    p.add_argument('--ledger',default='geometry_dags')
    p.add_argument('--shard',type=int,nargs=2,default=(0,1),metavar=('INDEX','COUNT'))
    p.add_argument('--out',type=Path,default=Path('replay-results'))
    p.add_argument('--index',type=int,nargs=2)
    o=p.parse_args()
    if not __debug__:raise RuntimeError('Run Python without -O so that exact assertions remain active.')
    if o.shard[1]<=0 or not 0<=o.shard[0]<o.shard[1]:p.error('shard requires 0 <= INDEX < COUNT')
    manifest=ROOT/'coverage.json'
    available=json.loads(manifest.read_text(encoding='utf8'))['polynomial_degrees'] if manifest.is_file() and o.stage in ('geometry','certificates','local') else None
    Ns=degrees(o.degree,available)
    if o.stage=='integrity':integrity()
    elif o.stage=='geometry':geometry(Ns,o.ledger)
    elif o.stage=='native':native(Ns)
    elif o.stage=='local':
        from local_rule_replay import replay
        replay(Ns,o.ledger,o.shard,o.out,o.index,parameters,proof_version,ROOT)
    elif o.stage=='certificates':
        from replay_named_rules import replay
        replay(Ns,o.ledger,o.shard,o.out,o.index,parameters,proof_version,arithmetic)
    elif o.stage=='arithmetic':arithmetic(Ns,o.shard,o.out,o.index)
    elif o.stage=='arithmetic-strict':
        os.environ['TZ_TAG_LIBRARY']='tag_audit.dll'
        os.environ['TZ_SCALAR_LIBRARY']='scalarlib.dll'
        arithmetic(Ns,o.shard,o.out/'strict-degree',o.index)
    elif o.stage=='collars':
        o.out.mkdir(parents=True,exist_ok=True)
        subprocess.run([sys.executable,str(ROOT/'verify_collars.py'),'--output',str(o.out/'collars.jsonl')],check=True)
if __name__=='__main__':main()
