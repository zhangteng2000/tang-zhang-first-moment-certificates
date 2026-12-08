"""Reprove the part of each primitive actually used by a closed-box proof graph."""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
from time import monotonic

from adaptive_v2 import result
from angular_bridge import calculation
from outward import I
from replay_named_rules import calculate, contained, modern
from verify_cover_dag import check, entries, inside, overlap
from wave_proof import close_one


def fits(box, allowed):
    cand = [v for v in allowed if overlap(v, box[2:]) is not None]
    if any(inside(box[2:], v) for v in cand):
        return True
    return len(cand) > 1 and contained(box, [(box[0], box[1], *v) for v in cand])


def local_proof(site, allowed, raw, collars):
    methods = Counter()
    nodes = 0
    pending = [site]
    angular = dict(algorithm='angular-bridge-1', grid=13, angles=4, panels=42, depth=9, budget=90, sub=7)
    integrated = dict(algorithm='integrated-split-1', grid=14, angles=4, panels=24, integrated_levels=1)
    for kind in ('angular', 'wave', 'integrated', 2, 4, 6, 8):
        todo = []
        for box in pending:
            if fits(box, allowed):
                continue
            if kind == 'angular':
                rec = calculation(box, angular, raw, collars)
            elif kind == 'wave':
                rec = close_one(box, I(1), (1, 1), raw, collars, 0)
            elif kind == 'integrated':
                rec = calculation(box, integrated, raw, collars)
            else:
                rec = result(box, I(1), (1, 1), raw, collars, kind)
            if bool(rec['certified']) != (not rec['pending']):
                raise ValueError('inconsistent recomputation')
            methods.update(rec.get('methods', {}))
            nodes += rec['nodes']
            for v in rec['pending']:
                v = tuple(v[:8])
                if v[:2] != site[:2] or not inside(v[2:], box[2:]):
                    raise ValueError(('out-of-box residual', box, v))
                if not fits(v, allowed):
                    todo.append(v)
        pending = list(dict.fromkeys(todo))
        if not pending:
            return nodes, methods
    raise RuntimeError(('local region requires further arithmetic', site, pending))


def replay(Ns, ledger_dir, shard, outdir, index, parameters, version, root):
    rawdir = root/'slabs_duhamel_1_1_80_3'
    raw = {i: entries(rawdir/f'{i}.txt') for i in range(20, 80)}
    collars, stamp = parameters(), version()
    outdir.mkdir(parents=True, exist_ok=True)
    for N in Ns:
        data = (root/ledger_dir/f'{N}.json').read_bytes()
        sig = hashlib.sha256(data).hexdigest()
        ledger = json.loads(data)
        check(ledger, rawdir)
        rules, graph = ledger['primitive_rules'], ledger['nodes']
        use = defaultdict(list)
        for b, key, children in graph:
            part = overlap(b, rules[key]['parent'][2:])
            allowed = [tuple(graph[k][0]) for k in children]
            use[key].append(((N,N,*part), allowed))
        wanted = [i for i in sorted(use) if i % shard[1] == shard[0] and
                  (not index or index[0] <= i <= index[1])]
        path = outdir/f'local-n{N+1}-{shard[0]}of{shard[1]}.jsonl'
        seen = set()
        if path.is_file():
            for line in path.read_text(encoding='utf8').splitlines():
                r = json.loads(line)
                i = r['index']
                if (r['ledger_sha256'] != sig or r['version'] != stamp or r['n'] != N+1 or
                    i in seen or i not in use or r['graph_uses'] != len(use[i]) or r['open'] != 0):
                    raise ValueError(('incompatible checkpoint', path, i))
                seen.add(i)
        with path.open('a', encoding='utf8') as f:
            for i in wanted:
                if i in seen:
                    continue
                tic = monotonic()
                methods = Counter()
                primitive = rules[i]['record']
                if modern(primitive):
                    nodes = calculate(primitive, raw, collars)
                    methods['replayed original arithmetic'] = 1
                else:
                    nodes = 0
                    for site, allowed in use[i]:
                        work, how = local_proof(site, allowed, raw, collars)
                        nodes += work
                        methods.update(how)
                r = dict(n=N+1, index=i, graph_uses=len(use[i]), nodes=nodes, open=0,
                         methods=dict(methods), ledger_sha256=sig, version=stamp, seconds=monotonic()-tic)
                print(json.dumps(r), file=f, flush=True)
                seen.add(i)
        if not set(wanted) <= seen:
            raise ValueError('missing local proof')
        print(json.dumps(dict(n=N+1, rules=len(wanted), graph_uses=sum(len(use[i]) for i in wanted),
                              shard=shard, verified=True)), flush=True)
