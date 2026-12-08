"""Recompute exclusions on wide degree intervals using the phase-sensitive angular integral."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
import os
from pathlib import Path
from time import monotonic

os.environ.setdefault('TZ_TAG_LIBRARY', 'tag_contact2.dll')
os.environ.setdefault('TZ_SCALAR_LIBRARY', 'scalar_fast.dll')
from adaptive_v2 import clipped
from cluster_cover import root
from interval_roots import native_roots
from oldjoint import test
from outward import I


def integral_calculation(box, settings, raw, collars):
    from coverage_geometry import condensed
    from fast_tag import direct, domain, early
    from integrated_band import direct as integral
    s = I(1)
    counts = Counter()
    pending = []
    nodes = 0

    def visit(v, depth):
        nonlocal nodes
        nodes += 1
        data = clipped(v, s, (1,1), raw, collars)
        if data is None:
            counts['reflection or native support'] += 1
            return
        n,m,N,a,y,x = data
        g,k,p = (settings[z] for z in ('grid','angles','panels'))
        radial = settings['algorithm'] == 'radial-split-1'
        if radial and early(N,a,s,y,x,46)[0]:
            counts['radial cancellation'] += 1
            return
        if integral(N,a,s,y,x,g,k,p)[0]:
            counts['integrated radial defect'] += 1
            return
        if radial and depth:
            bounds = (float(x.l),float(x.h))
        elif radial:
            accepted, info = direct(N,a,s,y,x,g,k,p,(0,1))
            if accepted:
                counts[info['method']] += 1
                return
            bounds = info['trace']
        else:
            accepted, bounds = domain(N,a,s,y,x,g,k,2)
            if accepted:
                counts['moment domain'] += 1
                return
        xl,xh = max(float(x.l),bounds[0]),min(float(x.h),bounds[1])
        if xl > xh:
            counts['moment trace'] += 1
            return
        al,ah,yl,yh = map(float, (a.l,a.h,y.l,y.h))
        v = (n,m,al,ah,yl,yh,xl,xh)
        if depth == 0:
            pending.append(v)
            return
        off = .22*(1-al)+.003
        size = ((m-n)/max(1., .09*n),
                math.log((1-al+2**-20)/(1-ah+2**-20))/.38 if al>.88 else (ah-al)/.05,
                math.log((yh-.74)/(yl-.74))/.38,
                math.log((1-xl+off)/(1-xh+off))/.67 if al>.88 and xl>.65 else (xh-xl)/.11)
        axis = max(range(4), key=size.__getitem__)
        if axis == 0 and n < m:
            middle = (n+m)//2
            visit((n,middle,*v[2:]),depth-1)
            visit((middle+1,m,*v[2:]),depth-1)
            return
        j = 2*axis
        lo,hi = v[j:j+2]
        if axis == 0 or hi <= lo:
            pending.append(v)
            return
        if axis == 1 and al > .88:
            cut = 1+2**-20-math.sqrt((1-lo+2**-20)*(1-hi+2**-20))
        elif axis == 2:
            cut = .74+math.sqrt((lo-.74)*(hi-.74))
        elif radial and axis == 3 and al > .88 and xl > .60:
            cut = 1+off-math.sqrt((1-lo+off)*(1-hi+off))
        else:
            cut = (lo+hi)/2
        if not lo < cut < hi:
            pending.append(v)
            return
        left,right = list(v),list(v)
        left[j+1] = right[j] = cut
        visit(tuple(left),depth-1)
        visit(tuple(right),depth-1)

    visit(tuple(box),settings['integrated_levels'])
    return dict(certified=not pending,pending=condensed(pending),nodes=nodes,methods=dict(counts))


def calculation(box, settings, raw, collars):
    if settings.get('algorithm') in ('integrated-split-1','radial-split-1'):
        return integral_calculation(box,settings,raw,collars)
    s = I(1)
    narrowed = clipped(tuple(box), s, (1, 1), raw, collars)
    if narrowed is None:
        return dict(certified=True, pending=[], nodes=1, methods={'reflection or native support': 1})
    n, m, _, a, y, x = narrowed
    yes, why, x, nodes = test(n, m, a, y, x, s, settings['grid'], settings['angles'],
                              settings['panels'], settings['depth'], settings['budget'],
                              1.-1.e-10, 'both', settings['sub'])
    holes = [] if yes else [[n, m, float(a.l), float(a.h), float(y.l), float(y.h),
                            float(x.l), float(x.h)]]
    return dict(certified=yes, pending=holes, nodes=nodes+1, methods={why: 1})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('native', type=Path)
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--shard', type=int, nargs=2, default=[0, 1])
    p.add_argument('--grid', type=int, default=13)
    p.add_argument('--angles', type=int, default=4)
    p.add_argument('--panels', type=int, default=40)
    p.add_argument('--depth', type=int, default=8)
    p.add_argument('--budget', type=int, default=75)
    p.add_argument('--sub', type=int, default=7)
    p.add_argument('--limit', type=int)
    p.add_argument('--integrated-levels', type=int)
    p.add_argument('--radial-first', action='store_true')
    o = p.parse_args()
    settings = {k: getattr(o, k) for k in ('grid', 'angles', 'panels', 'depth', 'budget', 'sub')}
    settings.update(target=[1, 1], algorithm='angular-bridge-1', libraries={})
    if o.integrated_levels is not None:
        settings.update(algorithm='radial-split-1' if o.radial_first else 'integrated-split-1',integrated_levels=o.integrated_levels)
    for name in (os.environ['TZ_TAG_LIBRARY'], 'midtrace.dll', 'angulartrace.dll', 'variance_trace.dll'):
        settings['libraries'][name] = hashlib.sha256((root/'baseline'/name).read_bytes()).hexdigest()
    raw = native_roots(o.native, 20, 79)
    collars = defaultdict(list)
    for line in (root/'collar_combined2.jsonl').read_text().splitlines():
        r = json.loads(line)
        for n in range(r['N'][0], r['N'][1]+1):
            collars[n].append((*r['Y'], r['exponent']))
    for strata in collars.values():
        strata.sort()
    items = [tuple(v) for s in o.input.read_text().splitlines() for v in json.loads(s)['pending']]
    items = list(dict.fromkeys(items))
    if o.limit is not None:
        items = items[:o.limit]
    o.output.parent.mkdir(parents=True, exist_ok=True)
    seen = {}
    if o.output.exists():
        for line in o.output.read_text().splitlines():
            r = json.loads(line)
            if r['settings'] != settings:
                raise ValueError('changed arithmetic settings')
            seen[r['index']] = tuple(r['root'])
    counts = Counter()
    with o.output.open('a') as out:
        for i in range(o.shard[0], len(items), o.shard[1]):
            box = items[i]
            if i in seen:
                if box != seen[i]:
                    raise ValueError(('changed input', i))
                continue
            tick = monotonic()
            row = calculation(box, settings, raw, collars)
            row.update(root=box, index=i, band=box[:2], seconds=monotonic()-tick, settings=settings)
            print(json.dumps(row), file=out, flush=True)
            counts.update(row['methods'])
    print(json.dumps(dict(input=len(items), shard=o.shard, methods=dict(counts))), flush=True)


if __name__ == '__main__':
    main()
