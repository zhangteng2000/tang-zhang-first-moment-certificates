"""Reconstruct the full boundary strip with exact endpoints, then re-evaluate every support claim."""
import argparse,json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parent

def read(file):return [json.loads(l) for l in file.read_text(encoding='utf-8-sig').splitlines() if l]

def targets(folder):
    base=read(folder/'collar_combined2.jsonl');source={f:read(folder/f) for f in {z['source'] for z in base}};selected=set()
    for n in range(20,80):
        floor=F(21,20);top=1+F(n-1,4)
        for row in sorted((r for r in base if r['N']==[n,n]),key=lambda r:r['Y']):
            lo,hi=map(F,row['Y']);assert lo<=floor and lo<=hi;cut=row['exponent'];assert type(cut)is int and 0<=cut<=18
            level=lo;src=row['source'];eligible=[]
            for i,s in enumerate(source[src]):
                if not s['N'][0]<=n<=s['N'][1] or s['exponent']>cut:continue
                if not(s.get('certified') is True or any(flag and j==s['exponent'] for j,flag,_ in s.get('checks',[]))):continue
                l,h=map(F,s['Y']);eligible.append((l,h,i))
            while level<hi:
                available=[(h,i) for l,h,i in eligible if l<=level<h]
                if not available:raise ValueError((n,src,level,hi))
                level,i=max(available);selected.add((src,i))
            floor=max(floor,hi)
        assert floor>=top,(n,floor,top)
    return base,[(src,i,source[src][i]) for src,i in sorted(selected)]

def recheck(src,r):
    from outward import I
    N=I(*r['N']);y=I(*r['Y']);dt=I(0,2.**-r['exponent']);a=1-dt
    if src.startswith('hurwitz'):
        from hurwitz_map import trace_loss
        from hurwitz_radial import test
        e=trace_loss(N,a,y,dt)
        if e is None:return True,{'method':'real trace'}
        for k in (7,9,10):
            ok,detail=test(N,a,y,1-e,k,delta=dt)
            if ok:return ok,dict(detail,truncation=k)
    elif src.startswith('newton'):
        from newton_collar import test
        return test(N,a,y,delta=dt)
    elif src=='collar_map.jsonl':
        from collar import check
        for nr,nc in ((42,32),(60,48),(84,64),(120,86)):
            ok,detail=check(N,dt,y,nr,nc)
            if ok:return ok,dict(detail,radial_grid=nr,angular_grid=nc)
    else:raise ValueError(src)
    return False,detail
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--folder',type=Path,default=root);p.add_argument('--output',type=Path);p.add_argument('--geometry-only',action='store_true');o=p.parse_args()
    base,calls=targets(o.folder);print(json.dumps(dict(degrees=60,combined_strata=len(base),largest_exponent=max(z['exponent'] for z in base),arithmetic_calls=dict(Counter(s for s,_,_ in calls)))),flush=True)
    if not o.geometry_only:
        known=set()
        if o.output and o.output.exists():known={(v['source'],v['index']) for v in read(o.output) if v['closed']}
        for src,i,r in calls:
            if (src,i) in known:continue
            ok,detail=recheck(src,r)
            if not ok:raise RuntimeError(('inconclusive',src,i,r,detail))
            row=dict(source=src,index=i,N=r['N'],Y=r['Y'],exponent=r['exponent'],closed=True,proof=detail)
            if o.output:
                with o.output.open('a') as out:out.write(json.dumps(row)+'\n')
            else:print(json.dumps(row),flush=True)
        print('All boundary support calls closed.',flush=True)
