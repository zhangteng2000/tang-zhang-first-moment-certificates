"""Recompute a sufficient union of original unrestricted high-degree interval certificates."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from contextlib import redirect_stdout
from fractions import Fraction as F
import hashlib
import io
import json
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import subprocess
from time import monotonic
from upstream_coverage_recheck import edge_lists
from upstream_grid_replay import jobs as base_jobs
from upstream_grouped_replay import fingerprint

ROOT=Path(__file__).resolve().parent
SRC=ROOT/'upstream_checked'/'sources'
def src_digest(file):
    seen={}
    def visit(p):
        if p in seen:return
        data=p.read_bytes();seen[p]=data
        for name in re.findall(rb'^\s*#\s*include\s*"([^"]+)"',data,re.M):visit(p.parent/name.decode('ascii'))
    visit(file)
    h=hashlib.sha256()
    for p in sorted(seen):
        h.update(p.name.encode()+b'\0'+hashlib.sha256(seen[p]).digest())
    return h.hexdigest()
def records(dir):
    return [json.loads(s) for s in dir.read_text(encoding='utf-8-sig').splitlines() if s.rstrip().endswith('}')] if dir.is_file() else []
def spans(n0,n1):
    hi=f'{1/math.sqrt(n0)+1e-10:.12f}';lo=f'{1/math.sqrt(n1)-1e-10:.12f}'
    assert F(lo)>0 and F(lo)**2*n1<=1<=F(hi)**2*n0
    return [hi,lo]
def build():
    tiers=(91,94,96,101,126,151,201);pool=defaultdict(list);extra=[];edges={};fragments={}
    for cut in tiers:
        d=SRC/f'cutoff-{cut}';edges[cut]=edge_lists(d/'replay.py')
        if (d/'fragments.json').is_file():fragments[cut]={tuple(z[:4]):z[4:] for z in json.loads((d/'fragments.json').read_text())}
        for reg,axes in [('middle',2),('boundary',3)]:
            rows=json.loads((d/(reg+'.json')).read_text())
            expected=({(i,j) for i in range(15,58 if cut==201 else 61) for j in range(31) if i*j<1024}
                      if axes==2 else {(i,j,k) for i in range(6) for j in range(15) for k in range(10)})
            assert len(rows)==len(expected) and {tuple(v[:axes]) for v in rows}==expected
            for row in rows:
                n0,n1=(200,250) if cut==201 else (150,200) if cut==151 else row[-2:]
                vals=(cut,reg,tuple(row[:axes]),n0,n1,tuple(row[axes:]))
                if cut>=151:extra.append(vals)
                else:pool[(reg,tuple(row[:axes]))].append(vals)
    chosen=list(extra);old=0
    for key,items in sorted(pool.items()):
        t=90
        while t<150:
            valid=[v for v in items if v[3]<=t<=v[4]]
            if not valid:raise ValueError(('degree gap',key,t))
            base=[v for v in valid if v[0]==91]
            if base:
                v=base[0];old+=1
            else:v=max(valid,key=lambda item:(item[4],-item[0]))
            chosen.append(v);t=v[4]+1
    base=set();basekeys={};from91={}
    for j in base_jobs('base',[],SRC/'cutoff-91'):
        k=fingerprint(j);basekeys[k]=j
        from91.setdefault((j[1],tuple(j[2][:2 if j[1]=='m' else 3])),[]).append(j)
    for r in records(ROOT/'upstream_base_replay.jsonl'):
        j=basekeys[r['key']];assert r['degree']==0 and r['grid']==j[1] and r['cell']==j[2] and r['program']==j[3] and r['args']==j[4]
        assert r['closed'] and r['last'].endswith(('open 0','open=0'));base.add(r['key'])
    assert len(base)==2137
    external=[];baseused=0;sig={}
    def add(cut,reg,key,n0,n1,exe,args):
        cache=(cut,exe)
        if cache not in sig:sig[cache]=src_digest(SRC/f'cutoff-{cut}'/(exe+'.cpp'))
        argv=list(map(str,args));finger=hashlib.sha256(json.dumps([sig[cache],argv],separators=(',',':')).encode()).hexdigest()
        external.append(dict(key=finger,cut=cut,grid=reg,cell=key,N=[n0,n1],program=exe,argv=argv,source=sig[cache]))
    for cut,reg,key,n0,n1,item in chosen:
        if cut==91:
            cached=from91['m' if reg=='middle' else 'b',key]
            assert all(fingerprint(j) in base for j in cached)
            baseused+=len(cached);continue
        exe,*params=item
        if cut<151:params=params[:-2]
        if reg=='boundary':
            a,y,m=[list(map(float,edges[cut][v])) for v in ('a','y','m')]
            i,j,k=key;pan,parts,dep,lim=params
            add(cut,reg,key,n0,n1,exe,[a[i],a[i+1],n0,n1,y[j],y[j+1],m[k],m[k+1],pan,parts,dep,lim]);continue
        k,j=key;b=spans(n0,n1)
        if exe=='fragment':
            for i in range(4):
                for h in range(4):
                    small,smallargs=fragments[cut][k,j,i,h][0],fragments[cut][k,j,i,h][1:]
                    al=(4*k+i)/256;au=(4*k+i+1)/256;dl=(4*j+h)/64;du=(4*j+h+1)/64
                    angular=small in ('angleKa','angleKa80','angerestr')
                    if cut==101:
                        if angular:args=[k,j,n0,n1,114,18,36,6500,al,au,dl,du]
                        else:args=[k,j,0,120,38,0,*b,al,au,38000,dl,du]
                    else:
                        p,t,d,l=smallargs
                        args=[k,j,n0,n1,p,t,d,l,al,au,dl,du] if angular else [k,j,0,p,d,0,*b,al,au,l,dl,du]
                    add(cut,reg,(*key,i,h),n0,n1,small,args)
            continue
        if cut==201:pan,dep,lim,ahi=params
        else:pan,dep,lim=params;ahi=.94
        args=([k,j,n0,n1,pan,10,dep,lim] if exe in ('angleK','angleK80') else [k,j,0,pan,dep,0,*b,.24,ahi,lim])
        add(cut,reg,key,n0,n1,exe,args)
    assert len({r['key'] for r in external})==len(external)
    return external,dict(covered_integer_parameters=[90,250],prior_cells_selected=old,prior_calls_checked=baseused,
                         by_source=dict(sorted(Counter(r['cut'] for r in external).items())),additional_calls=len(external))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--jobs',type=int,default=2);p.add_argument('--cxx',type=Path)
    p.add_argument('--plan',action='store_true');p.add_argument('--cuts',type=int,nargs='+');p.add_argument('--limit',type=int)
    p.add_argument('--cached-only',action='store_true',help='run only binary/source pairs already present')
    p.add_argument('--output',type=Path,default=ROOT/'upstream_high_actual.jsonl');p.add_argument('--summary',type=Path)
    o=p.parse_args();alljobs,summary=build()
    if o.plan:
        print(json.dumps(summary));return
    ref={q['key']:q for q in alljobs};before=set()
    for row in records(o.output):
        q=ref[row['key']]
        assert all(row[k]==(list(v) if isinstance(v,tuple) else v) for k,v in q.items())
        assert row['returncode']==0 and row['last'].endswith(('open 0','open=0')) and not row['stderr']
        before.add(row['key'])
    todo=[q for q in alljobs if q['key'] not in before and (not o.cuts or q['cut'] in o.cuts)]
    random.Random(265113).shuffle(todo)
    if o.limit:todo=todo[:o.limit]
    binaries=ROOT/'upstream_high_bins';binaries.mkdir(exist_ok=True)
    need={q['source']:q for q in todo};env=os.environ.copy()
    baseline={}
    for exe in (ROOT/'upstream_bins').glob('*.exe'):
        src91=SRC/'cutoff-91'/(exe.stem+'.cpp')
        if os.name=='nt' and src91.is_file():baseline[src_digest(src91)]=exe
    for sha,q in need.items():
        exe=binaries/(sha+'.exe');source=SRC/f"cutoff-{q['cut']}"/(q['program']+'.cpp')
        if not exe.is_file():
            if sha in baseline:
                shutil.copyfile(baseline[sha],exe)
                continue
            if o.cached_only:continue
            if os.name=='nt':
                zig=o.cxx or ROOT/'proof_deps'/'ziglang'/'zig.exe';cxx=[str(zig),'c++']
                env.update(ZIG_GLOBAL_CACHE_DIR=str(ROOT/'zig-global'),ZIG_LOCAL_CACHE_DIR=str(ROOT/'zig-local'))
            else:cxx=[str(o.cxx)] if o.cxx else ['g++']
            subprocess.run([*cxx,'-std=c++17','-O3','-ffp-contract=off',str(source),'-o',str(exe)],env=env,check=True)
    if o.cached_only:todo=[q for q in todo if (binaries/(q['source']+'.exe')).is_file()]
    def run(q):
        exe=binaries/(q['source']+'.exe');tic=monotonic()
        p0=subprocess.run([str(exe),*q['argv']],capture_output=True,text=True)
        last=(p0.stdout.strip().splitlines() or [''])[-1]
        if p0.returncode or p0.stderr or not last.endswith(('open=0','open 0')):raise ValueError((q,p0.returncode,last,p0.stderr))
        return dict(**q,returncode=p0.returncode,stderr=p0.stderr,last=last,seconds=monotonic()-tic)
    with ThreadPoolExecutor(max_workers=o.jobs) as pool,o.output.open('a') as f:
        future={};it=iter(todo)
        while True:
            while len(future)<o.jobs:
                q=next(it,None)
                if q is None:break
                future[pool.submit(run,q)]=q
            if not future:break
            task=next(as_completed(future));q=future.pop(task);row=task.result()
            f.write(json.dumps(row)+'\n');f.flush();before.add(q['key'])
    summary['verified_new_calls']=len(before);summary['remaining_calls']=len(ref.keys()-before)
    print(json.dumps(summary))
    if o.summary:o.summary.write_text(json.dumps(summary)+'\n',encoding='utf8')
if __name__=='__main__':main()
