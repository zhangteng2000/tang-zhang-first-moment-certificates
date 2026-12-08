"""Build closed radius and variance boxes from the native checker transcripts."""
from outward import I


def native_roots(src,first,last):
    raw={}
    for N in range(first,last+1):
        data=(src/f'{N}.txt').read_text().splitlines()
        if not data[-1].startswith('status='):raise ValueError(f'incomplete native degree {N}')
        raw[N]=[list(map(float.fromhex,row.split()[2:])) for row in data if row.startswith('GAP ')]
    return raw


def partition(raw,target=None):
    s=I(1) if target is None else I(target)
    sharp=s.l==1 and s.h==1
    allrows=[r for rows in raw.values() for r in rows]
    a0=float((I(1667)/5000).l) if sharp else max(0.,float((1/s-1).l))
    edge=sorted(set([max(a0,min(1.,t)) for r in allrows for t in r[:2]]+
                    [a0,1.]+[1-2.**-k for k in (4,5,7,10,14,19,25,32,40)]))
    floor=float((I(21)/20).l) if sharp else float(s.sq().l)
    high=1+(max(raw)-1)/4 if sharp else float((s.sq()+(max(raw)-1)*(s-.5).sq()).h)
    out=[]
    for l,h in zip(edge[:-1],edge[1:]):
        subset=sorted((max(floor,r[2]),min(high,r[3])) for r in allrows if r[0]<h and r[1]>l and r[3]>floor)
        merged=[]
        for a,b in subset:
            if b<a:continue
            if not merged or a>merged[-1][1]:merged.append([a,b])
            else:merged[-1][1]=max(merged[-1][1],b)
        for L,H in merged:
            cuts=sorted(set([L,H]+[v for v in (1.4,2.,3.,4.5,6.5,9.5,13.5,17.) if L<v<H]))
            out.extend([[l,h,u,v] for u,v in zip(cuts[:-1],cuts[1:])])
    return out
