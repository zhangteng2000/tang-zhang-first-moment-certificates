"""Phase-resolved one-factor primitive estimate with exact beta-integral weights."""
import argparse
from collections import Counter, defaultdict
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np
os.environ.setdefault('TZ_TAG_LIBRARY', 'tag_contact2.dll')
os.environ.setdefault('TZ_SCALAR_LIBRARY', 'scalar_fast.dll')
from adaptive_v2 import clipped
from cluster_cover import root
from coverage_geometry import condensed
from interval_roots import native_roots
from outward import I


def power(iv, k):
    result = I(1)
    while k:
        if k % 2:
            result = result * iv
        k //= 2
        if k:
            iv = iv.sq()
    return result


def cut(iv, index, count):
    # The identical rounded number is used as high and low on each internal face.
    def edge(j):
        return np.where(j == 0, iv.l, np.where(j == count, iv.h, iv.l+(iv.h-iv.l)*(j/count)))
    return I(edge(index), edge(index+1))


def test(n, a, y, x, resolution=(10, 7, 5)):
    if n < 5 or a.l <= 0 or a.h > 1 or y.l <= 1 or x.l > x.h:
        return False, 0
    m = n-1
    ell = 1/(1+a)
    h = 1-a.sq()
    low = (1+(y-1)/(1-ell)).l
    high = (1+((n-1)*(y-1)).sqrt()).mn(n-(n-1)*ell).h
    if low > high:
        return True, 0
    if (I(low)-3+2*ell).l <= 0:
        return False, 0
    ir, it, iv = np.indices(resolution).reshape(3, -1)
    radius = cut(I(low, high), ir, resolution[0])
    mean_r = (n-radius)/m
    square = (n*y-radius.sq())/m
    valid = ((mean_r.h >= ell.l) & (square.h >= mean_r.sq().l) &
             (square.l <= ((radius+ell)*mean_r-radius*ell).h))

    def interval(l, u):
        nonlocal valid
        valid = valid & (l <= u)
        # Degenerate placeholders are only used for already discarded combinations.
        return I(l, np.maximum(l, u))

    real_floor = ((1-mean_r)/a).mx((1-h*square)/(2*a))
    peak_real = interval((-radius).mx(radius-n*(1-x)).mx((1-h*radius.sq())/(2*a)).mx(n*x-m*mean_r).l,
                         radius.mn(n*x-m*real_floor).h)
    real_q = cut(peak_real, it, resolution[1])
    imag_q = (radius.sq()-real_q.sq()).pos().sqrt()
    real_mean = interval(real_floor.mx((n*x-real_q)/m).l, mean_r.mn((n*x-real_q)/m).h)
    imag_limit = (mean_r.sq()-real_mean.sq()).pos().sqrt().mn(
        (mean_r.sq()-(1-a*real_mean).sq()).pos().sqrt()/a)
    full_limit = (1-x.sq()).pos().sqrt().mn((1-(1-a*x).sq()).pos().sqrt()/a)
    imag_range = interval((-imag_limit).mx((-n*full_limit-imag_q)/m).l,
                          imag_limit.mn((n*full_limit-imag_q)/m).h)
    imag_mean = cut(imag_range, iv, resolution[2])
    modulus2 = (real_mean.sq()+imag_mean.sq()).mn(mean_r.sq())
    variance = (m*(square-modulus2)).pos()
    br = (m+2)*real_mean-real_q
    bi = (m+2)*imag_mean-imag_q
    dr = (m+1)*(real_mean*real_q-imag_mean*imag_q)
    di = (m+1)*(real_mean*imag_q+imag_mean*real_q)
    bb = br.sq()+bi.sq()
    dd = (m+1)**2*modulus2*radius.sq()
    cross = (m+1)*((m+2)*modulus2*real_q-radius.sq()*real_mean)

    def affine_squared(t):
        return ((br-t*dr).sq()+(bi-t*di).sq()).mn(bb-2*t*cross+t.sq()*dd).pos()

    tail_product = power(mean_r, m)
    tail_deviation = ((square-mean_r.sq()).pos()/(m-1)).sqrt()
    lower = mean_r-tail_deviation
    radau = (mean_r+(m-1)*tail_deviation)*power(lower.pos(), m-1)
    # A nonnegative lower node is known from the radial moment bound for the physical sample.
    tail_product = tail_product.mn(radau)
    tail_endpoint = tail_product.mn(power((1-2*a*real_mean+a.sq()*square).pos().sqrt(), m))
    mean_endpoint = (1-2*a*real_mean+a.sq()*modulus2).pos().sqrt().mn(mean_r)
    endpoint = (m+1)*(m+2)*modulus2*a*radius*tail_product/(n+1)
    endpoint = endpoint + affine_squared(a).sqrt()*mean_endpoint*tail_endpoint

    g = (radius-3+2*ell)/(m-2)
    beta1 = 1/(m*(m-1)*g.sq())
    tbar = 2*a/((m+1)*g)
    time_variance = 2*(m-1)*a.sq()/((m+1)**2*(m+2)*g.sq())
    rms = (affine_squared(tbar)+time_variance*dd).pos().sqrt()
    cost = endpoint+variance*a.sq()*beta1*rms
    needed = valid & ~(np.isfinite(cost.h) & (cost.h < bb.sqrt().l))
    return not np.any(needed), int(np.sum(needed))


def calculation(v, settings, raw, collars):
    closed = Counter()
    todo = []
    for n in range(v[0], v[1]+1):
        box = (n, n, *v[2:])
        data = clipped(box, I(1), (1, 1), raw, collars)
        if data is None:
            closed['native support or reflected variance'] += 1
            continue
        _, _, _, a, y, x = data
        for i in range(settings['x_parts']):
            part = cut(x, i, settings['x_parts'])
            yes, _ = test(n, a, y, part, tuple(settings['resolution']))
            if yes:
                closed['one-factor phase and beta integral'] += 1
            else:
                todo.append((n,n,float(a.l),float(a.h),float(y.l),float(y.h),float(part.l),float(part.h)))
    pending = condensed(todo)
    return dict(certified=not pending, pending=pending, nodes=sum(closed.values())+len(todo),
                methods=dict(closed))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('native', type=Path)
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--resolution', type=int, nargs=3, default=(10, 7, 5))
    p.add_argument('--x-parts', type=int, default=2)
    p.add_argument('--limit', type=int)
    p.add_argument('--shard', type=int, nargs=2, default=(0,1))
    opt = p.parse_args()
    cfg = dict(target=[1,1],algorithm='phase-resolvent-1',resolution=list(opt.resolution),x_parts=opt.x_parts)
    collars = defaultdict(list)
    for line in (root/'collar_combined2.jsonl').read_text().splitlines():
        r = json.loads(line)
        for n in range(r['N'][0], r['N'][1]+1):
            collars[n].append((*r['Y'], r['exponent']))
    for items in collars.values():
        items.sort()
    raw = native_roots(opt.native, 20,79)
    inputs = [tuple(v) for ln in opt.input.read_text().splitlines() for v in json.loads(ln)['pending']]
    inputs = list(dict.fromkeys(inputs))[:opt.limit]
    opt.output.parent.mkdir(exist_ok=True, parents=True)
    seen = {}
    if opt.output.is_file():
        for ln in opt.output.read_text().splitlines():
            rec = json.loads(ln)
            if rec['settings'] != cfg:
                raise ValueError('different settings')
            seen[rec['index']] = tuple(rec['root'])
    with opt.output.open('a') as outfile:
        for i in range(opt.shard[0], len(inputs), opt.shard[1]):
            v = inputs[i]
            if i in seen:
                if seen[i] != v:
                    raise ValueError('input ordering changed')
                continue
            t = monotonic()
            rec = calculation(v,cfg,raw,collars)
            rec.update(root=v,band=v[:2],index=i,seconds=monotonic()-t,settings=cfg)
            print(json.dumps(rec),file=outfile,flush=True)
