"""Extend exact angular integral exclusions across smaller radii and larger radial moments."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from weighted_radial_exact import radial_bound, verified_record


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--panels',type=int,choices=(16,32,64,128,256),default=32)
    p.add_argument('--degrees',type=int,nargs=2,default=(20,79))
    opt=p.parse_args()
    targets=defaultdict(dict)
    for path in sorted(opt.input.glob('*.jsonl')):
        for s in path.read_text(encoding='utf-8-sig').splitlines():
            if not s:continue
            for v in json.loads(s)['pending']:
                for n in range(max(v[0],opt.degrees[0]),min(v[1],opt.degrees[1])+1):
                    if v[3]>=1 or v[4]>1+(n-1)/4:continue
                    key=v[3],v[4]
                    targets[n][key]=max(v[7],targets[n].get(key,-1))
    opt.output.mkdir(parents=True,exist_ok=True)
    for n,table in sorted(targets.items()):
        top=1+(n-1)/4
        candidates=[]
        for (a,y),high in sorted(table.items(),key=lambda z:(-z[0][0],z[0][1])):
            def trial(k):
                b=(n,n,0.,a,y,top,k/4096,1.)
                return b,radial_bound(b,opt.panels)
            h=min(4096,max(0,int(high*4096)))
            box,cert=trial(h)
            if not cert['closed']:continue
            lo,hi=-1,h
            while hi-lo>1:
                mid=(lo+hi)//2
                test,out=trial(mid)
                if out['closed']:hi=mid;box,cert=test,out
                else:lo=mid
            if any(y0<=y and x0<=box[6] for a0,y0,x0,_,_ in candidates):continue
            candidates.append((a,y,box[6],box,cert))
        out=opt.output/f'{n}.jsonl';temp=out.with_suffix('.building')
        with temp.open('w',encoding='utf8') as handle:
            for i,(_,_,_,b,cert) in enumerate(candidates):
                row=dict(root=b,band=[n,n],index=i,pending=[],certified=True,nodes=1,
                         methods={cert['reason']:1},settings=dict(algorithm='weighted-angular-rational-1',
                         target=[1,1],panels=opt.panels),rational_certificate=cert)
                if not verified_record(row):raise ValueError('failure to replay exact generalized region')
                print(json.dumps(row),file=handle)
        temp.replace(out)
        print(json.dumps(dict(N=n,threshold_inputs=len(table),extended_certificates=len(candidates))),flush=True)


if __name__=='__main__':main()
