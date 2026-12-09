"""Verify the public file set, exact comparisons and closed covers used in the paper."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def digest(path):
    with path.open('rb') as stream:
        return sha256(stream.read()).hexdigest()


def integrity():
    seen = set()
    for row in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        expected, relative = row.split('  ', 1)
        path = (ROOT / relative).resolve()
        if not path.is_relative_to(ROOT) or relative in seen or digest(path) != expected:
            raise ValueError(f'Checksum failed: {relative}')
        seen.add(relative)
    if not seen:
        raise ValueError('Empty public checksum list')
    return len(seen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--integrity-only', action='store_true')
    parser.add_argument('--full-arithmetic', action='store_true',
                        help='Also recompute every contraction and leaf of family W.')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'reports')
    args = parser.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        parser.error('Run with Python assertions enabled.')
    if args.workers < 1:
        parser.error('--workers must be positive')
    count = integrity()
    print(f'{count} public files match SHA256SUMS.', flush=True)
    if args.integrity_only:
        return
    directory = args.output_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONUTF8='1')

    def run(script, *arguments, name=None, cwd=ROOT):
        logfile = directory / ((name or Path(script).stem) + '.log')
        print(f'{script} -> {logfile.name}', flush=True)
        with logfile.open('wb') as log:
            result = subprocess.run([sys.executable, '-X', 'utf8', str(script),
                                     *map(str, arguments)], cwd=cwd, env=env,
                                    stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'{script} exited {result.returncode}. See {logfile}')

    active = json.loads((ROOT / 'new4/primitive/active_checks.json').read_bytes())
    fixed = []
    for row in active['proofs']:
        for key in ('checker', 'log'):
            if digest(ROOT / 'new4/primitive' / row[key]) != row['sha256'][key]:
                raise ValueError(row[key])
        fixed.append('new4/primitive/' + row['checker'])
    fixed += [
        'new4/analytic/check_translated_canonical_barrier.py',
        'new4/analytic/check_multipeak_compression.py',
        'new4/analytic/check_dominant_without_eligibility_inner.py',
        'new4/analytic/check_nonuniform_unitary_obstruction.py',
        'new4/matrix/verify_new_scalar_identities.py',
        'new4/root/verify_symbolic_identities.py',
        'new2/derivations/verify_improved_concentration.py',
    ]
    for name in fixed:
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / Path(name).name
            shutil.copyfile(ROOT / name, copy)
            run(copy, cwd=tmp)

    run('check_certificates.py', '--tables', name='exact_tables')
    run('arithmetic/check_origin_negative.py')
    run('degrees/check_tables.py')
    run('radius/check_radius.py')
    run('new/replacements/verify_boundary.py', '--proof', ROOT / 'proof',
        '--output', directory / 'newton-boundary.json')
    run('new/replacements/verify_results.py', '--proof', ROOT / 'proof')
    run('proof/upstream_coverage_recheck.py')
    run('proof/audit_high_combined.py', ROOT / 'proof/upstream_high_actual.jsonl',
        '--out', directory / 'high-grid.json')
    grid = json.loads((directory / 'high-grid.json').read_bytes())
    if grid['scheduled_extra'] != 6543 or grid['remaining'] != 0:
        raise ValueError(grid)
    run('proof/audit_generation_links.py')
    run('review/check_closed_cover.py', ROOT / 'proof', directory / 'closed-cover.json')
    geometry = json.loads((directory / 'closed-cover.json').read_bytes())['totals']
    if (geometry['nodes'], geometry['rules'], geometry['roots'],
            geometry['nonempty_roots']) != (108873, 89472, 12874, 10679):
        raise ValueError(geometry)
    run('new2/angular_disabled/verify_chain.py', '--coverage-only',
        '--output', directory / 'angular-claims.json')
    run('new2/audit/audit_angular_scope.py', '--output-dir', directory)
    angular_table = directory / 'angular_applications.jsonl'
    if digest(angular_table) != digest(ROOT / 'new2/audit/angular_applications.jsonl'):
        raise ValueError('Regenerated angular applications differ from the deposited inputs')
    run('new2/audit/audit_angular_applications.py', '--applications', angular_table,
        '--output', directory / 'angular-cover.json')
    command = ['--root', ROOT, '--output-dir', directory / 'weighted', '--workers', args.workers]
    if args.full_arithmetic:
        command.append('--full-arithmetic')
    run('new4/matrix/verify_no_profiles.py', *command)
    weighted = json.loads((directory / 'weighted/summary.json').read_bytes())
    summary = dict(verified_files=integrity(), fixed_programs=len(fixed), geometry=geometry,
                   weighted=weighted, recomputed_weighted_arithmetic=args.full_arithmetic)
    (directory / 'public-summary.json').write_text(json.dumps(summary, indent=2)+'\n',
                                                  encoding='utf-8')
    print('Checks passed. See', directory / 'public-summary.json')


if __name__ == '__main__':
    main()
