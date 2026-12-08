#!/usr/bin/env python3
"""Verify the complete fourth-revision weighted replacement, from any path.

The default verifies every closed tree, every original application binding,
all 60 original geometry DAGs, and all stored independent arithmetic report
and source hashes.  --full-arithmetic additionally recomputes every recorded
contraction and accepted leaf before performing those same coverage checks.

The name refers only to the selected weighted replacement.  Other original
nonweighted joint-LP proof components are retained with their prior audits.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2],
                        help='Supplement root containing proof/, new3/, and new4/.')
    parser.add_argument('--output-dir', type=Path,
                        help='Verification reports; default: new4/matrix/verification/.')
    parser.add_argument('--full-arithmetic', action='store_true',
                        help='Fresh independent NumPy/MPFR replay of every leaf (can be slow).')
    parser.add_argument('--workers', type=int, default=4)
    options = parser.parse_args()
    assert options.workers >= 1
    root = options.root.resolve()
    branch = root/'new4/matrix'
    output = (options.output_dir or branch/'verification').resolve()
    output.mkdir(parents=True, exist_ok=True)
    checksums = json.loads((branch/'checksums.json').read_text())
    for name, digest in checksums['files'].items():
        candidate = (branch/name).resolve()
        assert candidate.is_relative_to(branch), ('payload path escapes branch', name)
        assert sha(candidate) == digest, ('changed fourth-revision payload', name)
    manifest_path = branch/'audit/delivery_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    assert len(manifest['runs']) == 30
    checker = branch/'midpoint_kernel/verify_geometry_overlay.py'
    if options.full_arithmetic:
        fresh = output/'fresh_arithmetic'
        fresh.mkdir(exist_ok=True)
        fresh_manifest = json.loads(json.dumps(manifest))
        jobs = []
        for row in fresh_manifest['runs']:
            for stage in row['stages']:
                for name in ('input', 'trace', 'pending', 'log', 'source', 'header',
                             'arithmetic_report', 'arithmetic_sources'):
                    stage[name] = str((manifest_path.parent/stage[name]).resolve())
                stored = json.loads(Path(stage['arithmetic_report']).read_text())
                parameters = stored['parameters']
                assert parameters['concentration_sha256'] is None
                report = fresh/f"{row['N']}.json"
                log = fresh/f"{row['N']}.log"
                kernel = Path(stage['arithmetic_sources'])
                command = [sys.executable, str(kernel/'replay_trace.py'),
                           '--N', str(row['N']), '--trace', stage['trace'],
                           '--panels', str(parameters['panels']),
                           '--max-panels', str(parameters['max_panels']),
                           '--version', parameters['version'], '--output', str(report)]
                jobs.append((row['N'], command, log, report))
                stage['arithmetic_report'] = str(report)

        def replay(job):
            degree, command, log, report = job
            with log.open('w') as stream:
                subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
            result = json.loads(report.read_text())
            assert result['status'] == 'ALL_RECORDED_RULES_VALIDATED'
            return dict(N=degree, status=result['status'],
                        nodes=result['state']['nodes'],
                        integral_leaves=result['state']['accepted_integral_leaves'])

        with ThreadPoolExecutor(max_workers=options.workers) as executor:
            futures = [executor.submit(replay, job) for job in jobs]
            for future in as_completed(futures):
                print(json.dumps(future.result()), flush=True)
        manifest_path = output/'fresh_arithmetic_manifest.json'
        manifest_path.write_text(json.dumps(fresh_manifest, indent=2)+'\n')
    command = [sys.executable, str(checker), '--proof', str(root/'proof'),
               '--application-manifest', str(manifest_path),
               '--inventory', str(root/'new3/joint/weighted_application_inputs'),
               '--source-inventory', str(root/'new3/joint/weighted_complete_inputs'),
               '--family-output', str(output/'complete_application_cover.json'),
               '--output', str(output/'geometry_overlay.json')]
    for name in ('new/replacements/results.json',
                 'new2/audit/angular_application_audit.json',
                 'new2/variance_direct/replay_result.json'):
        command.extend(('--prior-report', str(root/name)))
    subprocess.run(command, check=True)
    family = json.loads((output/'complete_application_cover.json').read_text())
    geometry = json.loads((output/'geometry_overlay.json').read_text())
    assert family['status'] == 'COMPLETE_ACTUAL_WEIGHTED_APPLICATION_COVER'
    assert geometry['status'] == 'ALL_60_GEOMETRY_DAGS_WITH_NEW_WEIGHTED_OVERLAY_VERIFIED'
    summary = dict(status='COMPLETE_WEIGHTED_REPLACEMENT_VERIFIED',
                   actual_applications=family['covered_actual_applications'],
                   source_claims=family['source_claims_with_all_actual_uses_covered'],
                   degree_families=len(family['degrees']),
                   original_geometry_dags=geometry['degrees_verified'],
                   replacement_nodes=family['nodes'],
                   replacement_integral_leaves=family['integral_leaves'],
                   pending_boxes=family['pending_boxes'],
                   fresh_arithmetic_replayed=options.full_arithmetic,
                   stored_payload_files_verified=len(checksums['files']),
                   old_weighted_arithmetic_calls=geometry['old_weighted_arithmetic_calls'],
                   family_report_sha256=sha(output/'complete_application_cover.json'),
                   geometry_report_sha256=sha(output/'geometry_overlay.json'),
                   checksums_sha256=sha(branch/'checksums.json'),
                   verifier_sha256=sha(Path(__file__)),
                   scope='All 4382 actual original weighted applications, associated with '
                         '2993 source claims, are replaced without radial profile enumeration. '
                         'All 60 original closed geometry DAGs retain their coverage. '
                         'Other nonweighted arithmetic retains its original proof and audit chains.')
    (output/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
