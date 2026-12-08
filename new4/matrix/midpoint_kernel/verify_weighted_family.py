#!/usr/bin/env python3
"""Bind every replacement tree to the complete selected weighted-rule family.

A manifest is a JSON object with a ``runs`` list. Each run has N and an
ordered ``stages`` list; each stage supplies input, trace, pending and log
paths. Optional source/header/binary paths are hashed in the report. Paths
are resolved relative to the manifest. A later stage must use exactly the
pending boxes of the preceding stage, in the same order. No pending root
is silently omitted. All selected source roots and all actual DAG uses
are independently checked against the original frozen geometry DAGs.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json
import sys

from verify_weighted_trace import inputs, verify_run

BASE = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def descendants(record):
    yield record
    for member in record.get('arithmetic', ()):
        yield from descendants(member)
    if 'underlying' in record:
        yield from descendants(record['underlying'])


def fraction_box(box):
    return tuple(F(value) for value in box)


def contained(inner, outer):
    return all(outer[j] <= inner[j] <= inner[j + 1] <= outer[j + 1]
               for j in (0, 2, 4))


def verify_inventory(directory, proof):
    """Re-read original DAGs, rather than trusting extraction totals."""
    directory = Path(directory)
    proof = Path(proof)
    sys.path.insert(0, str(proof))
    from audit_generation_links import key

    mapping = json.loads((directory / 'mapping.json').read_text())
    stored_records = {}
    for line in (directory / 'records.jsonl').read_text().splitlines():
        row = json.loads(line)
        assert row['id'] not in stored_records
        assert key(row['record']) == row['id']
        stored_records[row['id']] = row['record']
    assert set(mapping) == set(stored_records)
    initial_ids = defaultdict(list)
    for ident, row in mapping.items():
        record = stored_records[ident]
        assert row['root'] == record['root']
        assert record['certified'] and not record['pending']
        assert record['settings']['algorithm'] == 'weighted-angular-rational-1'
        assert record['root'][:2] == [row['N'], row['N']]
        initial_ids[row['N']].append((row['input_line'], ident))
    for N, rows in initial_ids.items():
        rows.sort()
        assert [j for j, _ in rows] == list(range(1, len(rows) + 1))
        initial_ids[N] = [ident for _, ident in rows]
        actual = inputs(directory / f'{N}.txt')
        expected = [fraction_box(mapping[ident]['root'][2:])
                    for ident in initial_ids[N]]
        assert actual == expected, ('initial input mismatch', N)

    observed = set()
    embedded = set()
    uses = []
    dag_hashes = {}
    for path in sorted((proof / 'geometry_dags').glob('*.json'),
                       key=lambda p: int(p.stem)):
        dag = json.loads(path.read_bytes())
        N = dag['N']
        dag_hashes[str(N)] = sha(path)
        seen = set()
        todo = [ident for ident in dag['rectangles'] if ident is not None]
        while todo:
            node_id = todo.pop()
            if node_id in seen:
                continue
            seen.add(node_id)
            node = dag['nodes'][node_id]
            todo.extend(node[2])
            rid = node[1]
            rule = dag['primitive_rules'][rid]
            record = rule['record']
            for child in descendants(record):
                if child.get('settings', {}).get('algorithm') != 'weighted-angular-rational-1':
                    continue
                ident = key(child)
                observed.add(ident)
                assert ident in mapping, ('missing source', N, rid, ident)
                assert child == stored_records[ident], ('source content mismatch', ident)
                assert mapping[ident]['N'] == N, ('wrong degree', ident, N)
                if child is not record:
                    embedded.add(ident)
            if record.get('settings', {}).get('algorithm') != 'weighted-angular-rational-1':
                continue
            ident = key(record)
            root = fraction_box(record['root'][2:])
            box = fraction_box(node[0])
            parent = fraction_box(rule['parent'][2:])
            use = tuple((max if j % 2 == 0 else min)(box[j], parent[j])
                        for j in range(6))
            if any(use[j] > use[j + 1] for j in (0, 2, 4)):
                continue
            assert contained(use, root), ('source does not cover application', N, rid, node_id)
            uses.append((ident, N, rid, node_id, use))
    assert observed == set(mapping), ('selected source mismatch', len(observed), len(mapping))
    assert not embedded, ('embedded weighted members need additional application accounting', embedded)
    actual_uses = []
    for line in (directory / 'applications.jsonl').read_text().splitlines():
        row = json.loads(line)
        actual_uses.append((row['id'], row['N'], row['rule'], row['node'], fraction_box(row['box'])))
    assert sorted(uses) == sorted(actual_uses), 'application inventory differs from original DAGs'
    assert len(mapping) == 2993 and len(uses) == 4382
    per_source = Counter(row[0] for row in uses)
    assert set(per_source) == set(mapping), 'selected source with no actual application'
    return mapping, dict(initial_ids), dict(
        source_roots=len(mapping), actual_applications=len(uses),
        degrees=len(initial_ids), original_dags=len(dag_hashes),
        dag_sha256=dag_hashes, applications_per_source=dict(per_source),
        mapping_sha256=sha(directory / 'mapping.json'),
        records_sha256=sha(directory / 'records.jsonl'),
        applications_sha256=sha(directory / 'applications.jsonl'),
        exact_application_containment=True,
    )


def verify_family(manifest_path, inventory, proof):
    manifest_path = Path(manifest_path).resolve()
    manifest = json.loads(manifest_path.read_text())
    parent = manifest_path.parent
    resolve = lambda path: (parent / path).resolve()
    mapping, initial_ids, inventory_report = verify_inventory(inventory, proof)
    stages_by_N = {}
    for run in manifest['runs']:
        N = run['N']
        assert N in initial_ids and N not in stages_by_N, ('invalid or duplicate run degree', N)
        stages_by_N[N] = run['stages']
    reports = []
    total_nodes = total_leaves = total_pending = 0
    completed_sources = set()
    unresolved_sources = set()
    for N in sorted(initial_ids):
        source_ids = initial_ids[N]
        origins = list(source_ids)
        expected = inputs(Path(inventory) / f'{N}.txt')
        stage_reports = []
        for stage_number, stage in enumerate(stages_by_N.get(N, ())):
            assert expected, ('unnecessary stage after complete coverage', N, stage_number)
            paths = {name: resolve(stage[name]) for name in ('input', 'trace', 'pending', 'log')}
            assert inputs(paths['input']) == expected, ('continuation input mismatch', N, stage_number)
            result, expected, origins = verify_run(N, paths['input'], paths['trace'],
                                                   paths['pending'], origins, paths['log'])
            result['stage'] = stage_number
            for name in ('source', 'header', 'binary'):
                if name in stage:
                    result[name + '_sha256'] = sha(resolve(stage[name]))
            for name in ('panels', 'cap', 'command'):
                if name in stage:
                    result[name] = stage[name]
            stage_reports.append(result)
            total_nodes += result['nodes']
            total_leaves += result['accepted_leaves']
        remaining_ids = set(origins) if expected else set()
        unresolved_sources.update(remaining_ids)
        completed_sources.update(set(source_ids) - remaining_ids)
        total_pending += len(expected)
        reports.append(dict(N=N, source_roots=len(source_ids), stages=stage_reports,
                            pending_boxes=len(expected), pending_source_ids=sorted(remaining_ids),
                            status='COMPLETE' if not expected else 'UNRESOLVED'))
    assert completed_sources.isdisjoint(unresolved_sources)
    assert completed_sources | unresolved_sources == set(mapping)
    return dict(
        status='COMPLETE_WEIGHTED_FAMILY' if not unresolved_sources else 'INCOMPLETE_WEIGHTED_FAMILY',
        inventory=inventory_report,
        complete_source_roots=len(completed_sources), unresolved_source_roots=len(unresolved_sources),
        covered_actual_applications=sum(inventory_report['applications_per_source'][key]
                                        for key in completed_sources),
        nodes=total_nodes, accepted_leaves=total_leaves, pending_boxes=total_pending,
        degrees=reports, manifest_sha256=sha(manifest_path),
        verifier_sha256=sha(Path(__file__)),
        trace_verifier_sha256=sha(Path(__file__).with_name('verify_weighted_trace.py')),
        scope='Exact original-source and actual-application binding, closed DFS coverage, '
              'and complete continuation bookkeeping. Directed arithmetic evaluations '
              'are justified separately by source audit and native replay.',
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True, type=Path)
    parser.add_argument('--inventory', type=Path, default=Path(__file__).with_name('weighted_complete_inputs'))
    parser.add_argument('--proof', type=Path, default=BASE / 'supplement/proof')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--allow-pending', action='store_true')
    options = parser.parse_args()
    result = verify_family(options.manifest, options.inventory, options.proof)
    options.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ('inventory', 'degrees')}, indent=2))
    if result['unresolved_source_roots'] and not options.allow_pending:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
