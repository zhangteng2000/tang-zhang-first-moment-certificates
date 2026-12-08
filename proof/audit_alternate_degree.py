"""Check the original rectangle, shard index and binary fingerprints of alternate-kernel replays."""
import argparse
from collections import Counter,defaultdict
import hashlib
import json
from pathlib import Path
import re

from proof_fingerprint import fingerprint
from verify_cover_dag import entries

ROOT=Path(__file__).resolve().parent


def validate(groups,root=ROOT):
    versions={fingerprint(root,strict=True,include_manifest=False)}
    if (root/'pre_weighted_arithmetic'/'replay_named_rules.py').is_file():
        versions.add(fingerprint(root,strict=True,include_manifest=False,previous_dispatch=True))
    if (root.parent/'SHA256SUMS').is_file():versions.add(fingerprint(root,strict=True))
    versions.add(fingerprint(root,strict=True,reference_manifest_sha256='732dc0ee920cdaf2a25d79248a49bac37695b85f9a14b3a980b0828a8a80830d'))
    observed=defaultdict(set);rectangles={};native_sha={};methods=Counter()
    for name,rows in groups:
        m=re.fullmatch(r'n(\d+)-(\d+)of(\d+)\.jsonl',name)
        if m is None:raise ValueError(('unexpected shard name',name))
        n,idx,count=map(int,m.groups())
        if not 21<=n<=80 or not 0<=idx<count:raise ValueError(('wrong degree or shard',name))
        N=n-1
        if n not in rectangles:
            f=root/'slabs_duhamel_1_1_80_3'/f'{N}.txt'
            rectangles[n]=entries(f);native_sha[n]=hashlib.sha256(f.read_bytes()).hexdigest()
        for r in rows:
            i=r['index']
            if (r['n']!=n or type(i) is not int or not 0<=i<len(rectangles[n]) or i%count!=idx or i in observed[n]
                or r['version'] not in versions or r['native_sha256']!=native_sha[n]
                or r['root']!=[N,N,*rectangles[n][i],-1.,1.] or r['open']!=0 or r['nodes']<1 or r['calls']<1
                or any(type(t) is not int or t<=0 for t in r['methods'].values())):
                raise ValueError(('invalid alternate-kernel result',name,i))
            methods.update(r['methods']);observed[n].add(i)
    return dict(kernels={s:hashlib.sha256((root/'baseline'/s).read_bytes()).hexdigest()
                         for s in ('tag_audit.dll','scalarlib.dll')},
                observed=sum(map(len,observed.values())),
                degrees={n:dict(checked=len(observed[n]),required=len(v),complete=len(observed[n])==len(v))
                         for n,v in sorted(rectangles.items())},methods=dict(methods))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path)
    p.add_argument('--require-degrees',nargs='+',type=int,default=[]);p.add_argument('--out',type=Path)
    o=p.parse_args()
    parts=[(f.name,[json.loads(l) for l in f.read_text(encoding='utf8').splitlines() if l.endswith('}')])
           for f in sorted(o.directory.glob('n*of*.jsonl'))]
    out=validate(parts)
    for n in o.require_degrees:
        if not out['degrees'].get(n,{}).get('complete'):raise ValueError(('not fully replayed',n))
    msg=json.dumps(out)
    if o.out:o.out.write_text(msg+'\n',encoding='utf8')
    print(msg,flush=True)


if __name__=='__main__':main()
