#!/usr/bin/env python3
"""Exact structural audit of the single full-source Minkowski experiment.

This verifies source binding and every closed DFS subdivision using Fraction.
It does not replace the directed arithmetic in checker_compressed.py.  An
optional independent complete replay must agree on every mathematical field.
The certified object is one original MEC-normalized source root, not a whole
method family or the all-degree theorem.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

IDENT = '8cbb6bb11119881bd1f9e44df9a4eab73f8c8095f7c08a2c92f52d0c9077dc76'
ORIGIN = 'layers1208/s2.jsonl'
LINE = 46
ORIGIN_SHA = '5499d1e57caf938510c772d5dbfdcafd307e9a6ba5526f66640be2a7cae45dde'
PACKED_SHA = '4e379e8ff33c254535cc1353be3b2b2dbe535b4e93e66f4ee2164d9b698fcd01'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rat(x):
    if isinstance(x, str):
        x = float.fromhex(x)
    assert isinstance(x, (int, float)) and math.isfinite(x)
    return F(x)


def box(values):
    assert len(values) == 6
    b = tuple(map(rat, values))
    assert all(b[k] <= b[k+1] for k in (0, 2, 4))
    return b


def claim_key(record):
    data = {k: record[k] for k in ('root', 'band', 'settings', 'certified')}
    data['pending'] = sorted(set(tuple(b[:8]) for b in record['pending']))
    for k in ('rational_certificate', 'partition_cut', 'methods', 'nodes'):
        if k in record:
            data[k] = record[k]
    if 'arithmetic' in record:
        data['arithmetic'] = [claim_key(v) for v in record['arithmetic']]
    if 'underlying' in record:
        data['underlying'] = claim_key(record['underlying'])
    data = json.dumps(data, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def accepted_key(row):
    b = box(row['box'])
    if 'contracted' in row:
        return (b, 'integral', box(row['contracted']), rat(row['rhs_upper']))
    return (b, row['rule'])


def members(record):
    yield record
    for row in record.get('arithmetic', ()):
        yield from members(row)
    if 'underlying' in record:
        yield from members(record['underlying'])


def verify(result_path, source_dir, proof):
    record = json.loads(result_path.read_bytes())
    assert record['source_record'] == IDENT
    assert record['N'] == 50 and record['passed'] is True
    assert record['remaining'] == [] and record['rejected'] == []
    assert record['panels'] == 128
    assert set(record['source_hashes']) == {'checker_compressed.py', 'binary_interval.py'}
    for name, digest in record['source_hashes'].items():
        assert sha(source_dir / name) == digest, ('source changed', name)

    index = json.loads((proof/'generation'/'index.json').read_bytes())
    assert index['source_files'][ORIGIN]['sha256'] == ORIGIN_SHA
    found = []
    with (proof/'generation'/'rows.jsonl').open('rb') as stream:
        for packed in stream:
            origin, lineno, row = json.loads(packed)
            if origin == ORIGIN and lineno == LINE:
                assert hashlib.sha256(packed).hexdigest() == PACKED_SHA
                found.extend(v for v in members(row) if claim_key(v) == IDENT)
    assert len(found) == 1
    original = found[0]
    assert original['pending'] == [] and original['root'][:2] == [50, 50]
    root = box(record['root'])
    assert root == box(original['root'][2:8])

    stack = [(root, 0)]
    accepted = []
    counts = Counter()
    bounds = []
    maximum_depth = 0
    contractions = 0
    for row in record['trace']:
        assert stack, 'extra trace row'
        raw, depth = stack.pop()
        assert box(row['input']) == raw and row['depth'] == depth
        maximum_depth = max(maximum_depth, depth)
        rule = row['rule']
        counts[rule] += 1
        if rule in ('split', 'integral'):
            cut = box(row['contracted'])
            assert all(raw[k] <= cut[k] <= cut[k+1] <= raw[k+1] for k in (0, 2, 4))
            contractions += (cut != raw)
            if rule == 'split':
                axis = row['axis']
                assert type(axis) is int and axis in (0, 1, 2)
                lo, hi = 2*axis, 2*axis+1
                mid = rat(row['midpoint'])
                assert cut[lo] < mid < cut[hi]
                left, right = list(cut), list(cut)
                left[hi] = right[lo] = mid
                stack.extend([(tuple(right), depth+1), (tuple(left), depth+1)])
            else:
                rhs = rat(row['rhs_upper'])
                assert 0 <= rhs < 1
                bounds.append(rhs)
                accepted.append((raw, 'integral', cut, rhs))
        else:
            assert rule in ('range', 'second moment/concentration', 'reflection')
            accepted.append((raw, rule))
    assert not stack, 'uncovered DFS branch'
    assert record['nodes'] == len(record['trace'])
    assert record['max_depth'] == maximum_depth
    assert Counter(map(accepted_key, record['accepted'])) == Counter(accepted)
    assert max(bounds, default=F(0)) == rat(record['worst_upper'])
    assert sum(counts.values()) == record['nodes']
    return record, {
        'status': 'PASS',
        'scope': 'One complete original arithmetic-member root; the other members of the containing generation row are retained',
        'source_record': IDENT, 'original_origin': ORIGIN, 'original_line': LINE,
        'original_source_sha256': ORIGIN_SHA, 'original_packed_row_sha256': PACKED_SHA,
        'result_sha256': sha(result_path), 'source_hashes': record['source_hashes'],
        'N': 50, 'nodes': record['nodes'], 'leaf_count': len(accepted),
        'rules': dict(counts), 'max_depth': maximum_depth,
        'proper_contractions': contractions,
        'worst_rhs_exact': str(max(bounds)), 'margin_exact': str(1-max(bounds)),
        'geometric_arithmetic': 'Python standard-library Fraction; no tolerances',
        'arithmetic_limit': 'This structural audit checks all trace faces and source bindings; it does not itself recompute interval inequalities.'
    }


def main():
    parser = argparse.ArgumentParser()
    here = Path(__file__).resolve().parent
    parser.add_argument('--result', type=Path, default=here/'source_compressed_result.json')
    parser.add_argument('--source-dir', type=Path, default=here)
    parser.add_argument('--proof', type=Path, required=True)
    parser.add_argument('--compare-run', type=Path)
    parser.add_argument('--recompute', action='store_true',
                        help='Run all 853 directed-arithmetic nodes afresh; requires numpy and gmpy2')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    recorded, report = verify(args.result, args.source_dir, args.proof)
    temporary = None
    if args.recompute:
        assert not args.compare_run, 'choose --recompute or --compare-run'
        temporary = tempfile.TemporaryDirectory(prefix='minkowski-independent-')
        args.compare_run = Path(temporary.name)/'fresh.json'
        subprocess.run([sys.executable, str(args.source_dir/'checker_compressed.py'),
                        '--panels', '128', '--max-nodes', '10000',
                        '--output', str(args.compare_run)], check=True)
    if args.compare_run:
        fresh, fresh_report = verify(args.compare_run, args.source_dir, args.proof)
        recorded.pop('seconds', None)
        fresh.pop('seconds', None)
        assert fresh == recorded, 'independent replay differs in a mathematical field'
        report['independent_complete_arithmetic_replay'] = 'PASS: every field except elapsed seconds agrees'
        report['independent_result_sha256'] = sha(args.compare_run)
    if temporary is not None:
        temporary.cleanup()
    report['validator_sha256'] = sha(Path(__file__))
    rendered = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    print(rendered, end='')


if __name__ == '__main__':
    main()
