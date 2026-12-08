"""Recompute a declared modern primitive and compare its outward residual with the recorded boxes."""
import hashlib
import json
import os
from pathlib import Path
import sys
from time import monotonic
from verify_cover_dag import check,entries,overlap
from release_runtime import ROOT
from outward import I
from adaptive_v2 import result
from angular_bridge import calculation as angular_calculation
from guided_recheck import calculation as guided_calculation
from variance_sweep import refine as variance_refine
from wave_proof import close_one

from ledger_profile import modern

def contained(v,holes):
    """Closed-box union contains v. Probe every required endpoint and open strip with exact rationals."""
    from fractions import Fraction as F
    for degree in range(v[0],v[1]+1):
        cells=[q[2:] for q in holes if q[0]<=degree<=q[1]]
        def axis(boxes,start):
            if not boxes:return False
            if start==6:return True
            low,high=map(F,v[2+start:4+start])
            edges={low,high}
            for b in boxes:
                edges.update(F(t) for t in b[start:start+2] if low<=t<=high)
            edges=sorted(edges);samples=edges+[(l+h)/2 for l,h in zip(edges,edges[1:])]
            return all(axis([q for q in boxes if q[start]<=t<=q[start+1]],start+2) for t in samples)
        if not axis(cells,0):return False
    return True
def validate_single(row,raw,collars):
    b=tuple(row['root']);cfg=row['settings'];target=tuple(cfg['target'])
    if len(b)!=8 or target!=(1,1) or row['certified']!=bool(not row['pending']):raise ValueError('invalid arithmetic record')
    if cfg['algorithm']=='integer-wave-1':
        ans=close_one(b,I(1),target,raw,collars,cfg['level'])
    elif cfg['algorithm']=='adaptive-proof-2':
        ans=result(b,I(1),target,raw,collars,cfg['depth'])
    elif cfg['algorithm'] in ('angular-bridge-1','integrated-split-1','radial-split-1'):
        ans=angular_calculation(b,cfg,raw,collars)
    elif cfg['algorithm']=='guided-single-1':
        ans=guided_calculation(b,cfg,raw,collars)
    elif cfg['algorithm']=='native-single-box' and cfg.get('library')=='tag_contact2.dll':
        from probe_new_kernels import Kernel
        if not hasattr(validate_single,'kernel'):
            validate_single.kernel=Kernel('tag_contact2.dll')
        code,_=validate_single.kernel.check(b,[1,1],cfg['grid'],cfg['angles'],cfg['panels'],cfg['mode'])
        ans=dict(pending=[] if code==1 else [b],nodes=1)
    elif cfg['algorithm']=='reflected-variance':
        pending,nodes=variance_refine(b,I(1),cfg['levels'])
        ans=dict(pending=pending,nodes=nodes)
    else:raise ValueError('unsupported primitive')
    old={tuple(v[:8]) for v in row['pending']};new={tuple(v[:8]) for v in ans['pending']}
    if not new<=old:
        for v in new-old:
            if not contained(v,old):raise ValueError(('fresh interval proof needs an extra region',b,v))
    return ans['nodes']
def calculate(row,raw,collars):
    if row['settings']['algorithm']=='weighted-angular-rational-1':
        from weighted_radial_exact import verified_record
        if not verified_record(row):raise ValueError('failed exact angular-radial certificate')
        return row['settings']['panels']
    if row['settings']['algorithm']=='projected-support-1':
        from support_geometry import supports
        underlying=row['underlying']
        if (row['settings']['target']!=[1,1] or row['certified']!=bool(not row['pending']) or
            not modern(underlying) or not supports(row['root'],row['pending'],underlying)):
            raise ValueError('incorrect arithmetic restriction')
        if getattr(calculate,'support_source',None) is not raw:
            calculate.support_source=raw;calculate.support_cache=set()
        key=hashlib.sha256(json.dumps(underlying,sort_keys=True,separators=(',',':')).encode()).digest()
        if key in calculate.support_cache:return 0
        nodes=calculate(underlying,raw,collars);calculate.support_cache.add(key)
        return nodes
    if row['settings']['algorithm']!='native-interval-composition':return validate_single(row,raw,collars)
    it=iter(row['arithmetic'])
    def descend(v):
        child=next(it)
        if tuple(child['root'])!=tuple(v):raise ValueError('wrong arithmetic subbox')
        nodes=validate_single(child,raw,collars)
        return nodes+sum(descend(h) for h in child['pending'])
    n=descend(row['root'])
    if next(it,None) is not None:raise ValueError('unreferenced arithmetic')
    return n
def replay(Ns,ledgerdir,shard,outdir,index,parameters,version,arithmetic):
    rawdir=ROOT/'slabs_duhamel_1_1_80_3'
    raw={k:entries(rawdir/f'{k}.txt') for k in range(20,80)};collars=parameters();tag=version()
    outdir.mkdir(parents=True,exist_ok=True)
    for N in Ns:
        file=ROOT/ledgerdir/f'{N}.json';data=file.read_bytes();obj=json.loads(data);check(obj,rawdir)
        sha=hashlib.sha256(data).hexdigest();rules=obj['primitive_rules']
        if not all(modern(v['record']) for v in rules):
            print(json.dumps(dict(n=N+1,mode='independent arithmetic on original rectangles')),flush=True)
            arithmetic([N],shard,outdir,index);continue
        name=outdir/f'rules-n{N+1}-{shard[0]}of{shard[1]}.jsonl';seen=set()
        if name.is_file():
            with name.open(encoding='utf8') as f:
                for line in f:
                    row=json.loads(line);i=row['index']
                    if row['version']!=tag or row['ledger_sha256']!=sha or not row['proved'] or not 0<=i<len(rules) or i in seen:raise ValueError(('invalid saved record',name,i))
                    seen.add(i)
        wanted=[i for i in range(len(rules)) if i%shard[1]==shard[0] and (not index or index[0]<=i<=index[1])]
        with name.open('a',encoding='utf8') as f:
            for i in wanted:
                if i in seen:continue
                t=monotonic();num=calculate(rules[i]['record'],raw,collars)
                f.write(json.dumps(dict(n=N+1,index=i,ledger_sha256=sha,version=tag,proved=True,nodes=num,seconds=monotonic()-t))+'\n')
                f.flush();seen.add(i)
        if not set(wanted)<=seen:raise ValueError('incomplete arithmetic replay')
        print(json.dumps(dict(n=N+1,requested_rules=len(wanted),verified_rules=len(wanted),shard=shard)),flush=True)
