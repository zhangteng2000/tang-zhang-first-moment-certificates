"""Compare fresh unrestricted high-degree runs with the source-derived schedule."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from upstream_high_replay import build, records


def validate_rows(data):
    jobs, plan = build()
    wanted = {j['key']: j for j in jobs}
    seen = {}
    for row in data:
        job = wanted[row['key']]
        for key, value in job.items():
            if row[key] != (list(value) if isinstance(value, tuple) else value):
                raise ValueError((key, row['key']))
        digest = hashlib.sha256(json.dumps([row['source'], row['argv']], separators=(',', ':')).encode()).hexdigest()
        if digest != row['key'] or row['returncode'] != 0 or row['stderr'] or not row['last'].endswith(('open=0', 'open 0')):
            raise ValueError(('unsuccessful or mismatched source call', row))
        if row['key'] in seen and seen[row['key']] != row['last']:
            raise ValueError(('inconsistent repeat', row['key']))
        seen[row['key']] = row['last']
    by_cut = Counter(wanted[k]['cut'] for k in seen)
    return dict(integer_range=plan['covered_integer_parameters'], original_base_calls=plan['prior_calls_checked'],
                scheduled_extra=len(jobs), actually_recomputed=len(seen), remaining=len(wanted.keys()-seen.keys()),
                actual_by_cut=dict(sorted(by_cut.items())), scheduled_by_cut=plan['by_source'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('logs', type=Path, nargs='+')
    parser.add_argument('--out', type=Path)
    opt = parser.parse_args()
    report = json.dumps(validate_rows(r for path in opt.logs for r in records(path)), sort_keys=True)
    if opt.out:
        opt.out.write_text(report+'\n', encoding='utf8')
    print(report)
