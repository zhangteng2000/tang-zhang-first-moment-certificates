#!/usr/bin/env python3
"""Verify replacement of every actual weighted-rule use in the original DAGs.

This verifies the actual-application scope, not unused portions of broader
source roots. Every stage is linked by exact pending-box identity. Optional
arithmetic reports must account for every recorded row and accepted leaf.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json

from verify_weighted_family import verify_inventory
from verify_weighted_trace import inputs, verify_run

BASE = Path(__file__).resolve().parents[2]
JOINT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def application_inventory(directory, source_inventory, proof):
    _, _, original = verify_inventory(source_inventory, proof)
    directory = Path(directory)
    mapping = json.loads((directory/'mapping.json').read_text())
    manifest = json.loads((directory/'manifest.json').read_text())
    assert manifest['original_dag_sha256'] == original['dag_sha256']
    assert manifest['source_application_inventory_sha256'] == original['applications_sha256']
    required = {}
    for line in (Path(source_inventory)/'applications.jsonl').read_text().splitlines():
        row = json.loads(line)
        identifier = f"{row['N']}:{row['rule']}:{row['node']}:{row['id']}"
        required[identifier] = (row['N'], row['rule'], row['node'], row['id'], tuple(F(v) for v in row['box']))
    observed = {}
    degree_ids = defaultdict(list)
    for ident, root in mapping.items():
        N = root['N']
        assert root['root'][:2] == [N, N]
        box = tuple(F(value) for value in root['root'][2:])
        assert all(box[j] <= box[j+1] for j in (0, 2, 4))
        assert root['applications']
        for use in root['applications']:
            key = use['application_id']
            assert key not in observed, ('repeated application', key)
            observed[key] = (use['N'], use['rule'], use['node'], use['source_id'], box)
        degree_ids[N].append((root['input_line'], ident))
    assert observed == required, 'application roots differ from the original DAG use boxes'
    assert len(required) == 4382
    assert len({row[3] for row in required.values()}) == 2993
    for N, rows in degree_ids.items():
        rows.sort()
        assert [line for line, ident in rows] == list(range(1, len(rows)+1))
        ids = [ident for line, ident in rows]
        assert inputs(directory/f'{N}.txt') == [tuple(F(value) for value in mapping[key]['root'][2:]) for key in ids]
        degree_ids[N] = ids
    return mapping, dict(degree_ids), dict(actual_applications=4382, original_source_ids=2993,
                                           unique_input_boxes=len(mapping), degree_domains=len(degree_ids),
                                           original_dag_sha256=original['dag_sha256'],
                                           application_mapping_sha256=sha(directory/'mapping.json'),
                                           exact_original_application_binding=True)


def verify(options):
    mapping, degree_ids, inventory = application_inventory(options.inventory, options.source_inventory, options.proof)
    manifest_path = options.manifest.resolve()
    manifest = json.loads(manifest_path.read_text())
    resolve = lambda value: (manifest_path.parent/value).resolve()
    runs = {}
    for row in manifest['runs']:
        assert row['N'] in degree_ids and row['N'] not in runs
        runs[row['N']] = row['stages']
    reports = []
    pending_roots = set()
    arithmetic_missing = []
    total_nodes = integral_leaves = pending_boxes = 0
    for N in sorted(degree_ids):
        origins = list(degree_ids[N])
        expected = inputs(options.inventory/f'{N}.txt')
        stages = []
        for number, stage in enumerate(runs.get(N, ())):
            assert expected, ('extra stage after complete application closure', N, number)
            paths = {name: resolve(stage[name]) for name in ('input','trace','pending','log')}
            assert inputs(paths['input']) == expected, ('pending continuation mismatch', N, number)
            report, expected, origins = verify_run(N, paths['input'], paths['trace'], paths['pending'], origins, paths['log'])
            report['stage'] = number
            for name in ('source','header','binary'):
                if name in stage:
                    report[name+'_sha256'] = sha(resolve(stage[name]))
            if 'arithmetic_report' in stage:
                arithmetic_path = resolve(stage['arithmetic_report'])
                arithmetic = json.loads(arithmetic_path.read_text())
                assert arithmetic['status'] == 'ALL_RECORDED_RULES_VALIDATED', ('arithmetic incomplete', N, number)
                assert arithmetic['trace_sha256'] == report['trace_sha256']
                assert arithmetic['parameters']['N'] == N
                assert arithmetic['state']['nodes'] == report['nodes']
                assert arithmetic['state']['last_verified_line'] == report['nodes']
                assert arithmetic['state']['accepted_integral_leaves'] == report['integral_leaves']
                assert {int(k):v for k,v in arithmetic['state']['rules'].items()} == report['rules']
                assert arithmetic['state']['worst_independent_upper'] < 1
                if 'arithmetic_sources' in stage:
                    directory = resolve(stage['arithmetic_sources'])
                    assert arithmetic['source_sha256'] == {name:sha(directory/name) for name in arithmetic['source_sha256']}
                else:
                    arithmetic_missing.append((N, number, 'source paths not bound'))
                report['independent_arithmetic_report_sha256'] = sha(arithmetic_path)
                report['independent_arithmetic_source_sha256'] = arithmetic['source_sha256']
                report['independent_worst_upper'] = arithmetic['state']['worst_independent_upper']
            else:
                arithmetic_missing.append((N, number, 'arithmetic report missing'))
            total_nodes += report['nodes']
            integral_leaves += report['integral_leaves']
            stages.append(report)
        unresolved = set(origins) if expected else set()
        pending_roots.update(unresolved)
        pending_boxes += len(expected)
        reports.append(dict(N=N, initial_application_boxes=len(degree_ids[N]), stages=stages,
                            pending_boxes=len(expected), unresolved_input_ids=sorted(unresolved),
                            status='COMPLETE' if not expected else 'UNRESOLVED'))
    complete_roots = set(mapping)-pending_roots
    covered_applications = {use['application_id'] for key in complete_roots for use in mapping[key]['applications']}
    unresolved_sources = {use['source_id'] for key in pending_roots for use in mapping[key]['applications']}
    arithmetic_complete = not arithmetic_missing
    complete = not pending_roots and (arithmetic_complete or not options.require_arithmetic)
    return dict(status='COMPLETE_ACTUAL_WEIGHTED_APPLICATION_COVER' if complete else 'INCOMPLETE_ACTUAL_WEIGHTED_APPLICATION_COVER',
                inventory=inventory, covered_actual_applications=len(covered_applications),
                unresolved_actual_applications=4382-len(covered_applications),
                source_claims_with_all_actual_uses_covered=2993-len(unresolved_sources),
                complete_input_boxes=len(complete_roots), unresolved_input_boxes=len(pending_roots),
                nodes=total_nodes, integral_leaves=integral_leaves, pending_boxes=pending_boxes,
                independent_arithmetic_complete=arithmetic_complete, missing_arithmetic=arithmetic_missing,
                degrees=reports, manifest_sha256=sha(manifest_path), verifier_sha256=sha(Path(__file__)),
                trace_verifier_sha256=sha(JOINT/'verify_weighted_trace.py'),
                scope='Every actual use of the selected weighted rule in the original 60 geometry DAGs. '
                      'The target is all 4382 original applications associated with 2993 source claims; '
                      'unused portions of broader original source roots are not claimed to be covered.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--inventory', type=Path, default=JOINT/'weighted_application_inputs')
    parser.add_argument('--source-inventory', type=Path, default=JOINT/'weighted_complete_inputs')
    parser.add_argument('--proof', type=Path, default=BASE/'supplement/proof')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--require-arithmetic', action='store_true')
    parser.add_argument('--allow-incomplete', action='store_true')
    options = parser.parse_args()
    result = verify(options)
    options.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key:value for key,value in result.items() if key not in ('inventory','degrees')}, indent=2))
    if result['status'].startswith('INCOMPLETE') and not options.allow_incomplete:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
