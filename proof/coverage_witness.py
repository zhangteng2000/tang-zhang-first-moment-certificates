"""Extract the primitive interval records used by a successful geometric cover."""
import argparse,json
from collections import Counter
from pathlib import Path
from audit_tag_tree import key,contained
from coverage_geometry import handle
from outward import I
from ledger_profile import modern

def record_map(dirs,band,target,s):
    out={}
    for d in dirs:
        for p in sorted(d.glob('*.jsonl')) if d.is_dir() else [d]:
            if not p.is_file():continue
            for line in p.read_text(encoding='utf-8-sig').splitlines():
                if not line.endswith('}'):continue
                r=json.loads(line);b=r['band'];t=r.get('settings',{}).get('target',[1,1])
                if t[0]*target[1]!=t[1]*target[0] or b[0]>band[1] or b[1]<band[0]:continue
                u=key(r['root'],b,s);ch=tuple(sorted(set(key(c,b,s) for c in r['pending'])))
                assert b[0]<=u[0]<=u[1]<=b[1] and all(contained(c,u) for c in ch)
                if u in ch:continue
                src=d.name
                rank=(0 if src.startswith('clean_exact') else 1 if ('hybrid' in src or 'finish' in src or 'discrete' in src or 'cluster' in src)
                      else 2 if src.startswith(('middle','angular','integral','tag_target')) else 3)
                if modern(r):rank=-4
                clean=dict(r)
                clean['pending']=[list(c[:8]) for c in r['pending']]
                for name in ('excess','upper','score','trace','details'):
                    clean.pop(name,None)
                rr=dict(source=src+'/'+p.name,row=clean)
                if (u,ch) not in out or rank<out[u,ch][0]:out[u,ch]=(rank,rr)
    return {k:v[1] for k,v in out.items()}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('native',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('dirs',type=Path,nargs='+');p.add_argument('--band',nargs=2,type=int,required=True)
    p.add_argument('--target',nargs=2,type=int,default=[1,1]);p.add_argument('--partial',action='store_true')
    o=p.parse_args();s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1]
    chosen=set();band=tuple(o.band)
    report=handle(o.native,o.dirs,band,s,None,3000,None,o.target,chosen)
    if report['open'] and not o.partial:raise RuntimeError(report)
    available=record_map(o.dirs,band,o.target,s)
    used=[available[k] for k in sorted(chosen) if k in available]
    o.dest.parent.mkdir(parents=True,exist_ok=True)
    with o.dest.open('w') as out:
        for r in used:out.write(json.dumps(r)+'\n')
    sources=Counter(r['source'].split('/')[0] for r in used)
    print(json.dumps(dict(**report,used=len(used),native_projections=len(chosen)-len(used),sources=sources)),flush=True)
