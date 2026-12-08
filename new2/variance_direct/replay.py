#!/usr/bin/env python3
"""Compile and replay the entire real-segment-only variance exclusion.

Every integer N=19,...,99 and every a in [0,1] is included. The m range is
[0,sqrt(21/22)], from the already proved concentration constant 11/10.
No through-w0 contour estimate is compiled or called.
"""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

BASE = Path(__file__).resolve().parent
BANDS = [(19,27),(28,39),(40,55),(56,70),(71,84),(85,99)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cxx', default='g++')
    ap.add_argument('--mpfr-include', type=Path)
    ap.add_argument('--mpfr-library', default='mpfr', help='Use :libmpfr.so.6 if no unversioned linker name exists.')
    ap.add_argument('--output', type=Path, default=BASE/'replay_result.json')
    ap.add_argument('--jobs', type=int, default=3)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory(prefix='tz-variance-direct-') as tmp:
        exe = Path(tmp)/'verify_direct'
        command = [args.cxx, '-O3', '-std=c++17', '-ffp-contract=off']
        if args.mpfr_include:
            command += ['-I', str(args.mpfr_include.resolve())]
        command += [str(BASE/'verify_direct.cpp'), '-l'+args.mpfr_library, '-lgmp', '-o', str(exe)]
        subprocess.run(command, check=True, capture_output=True, text=True)

        def replay(band):
            lo,hi = band
            cmd = [str(exe), str(lo), str(hi), '112', '22']
            result = subprocess.run(cmd, check=False, capture_output=True, text=True)
            assert result.returncode == 0, (band, result.returncode, result.stdout, result.stderr)
            assert not result.stderr, (band, result.stderr)
            rows = result.stdout.splitlines()
            assert len(rows) == 8, (band, rows)
            counts = []
            for k,row in enumerate(rows,1):
                m = re.fullmatch(r'a (\d+)/8 closed (\d+) open 0', row)
                assert m and int(m[1]) == k, (band,row)
                counts.append(int(m[2]))
            assert counts == sorted(counts)
            return {'N':[lo,hi], 'panels':112, 'maxdepth':22,
                    'returncode':result.returncode, 'terminal_intervals':counts[-1],
                    'transcript':rows}

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            blocks = list(pool.map(replay, BANDS))
        report = {
            'status':'PASS',
            'statement':'s<=21/20 is excluded for exact-level interior configurations for every integer N=19..99.',
            'method':'Real-segment direct estimate, reflected angular lower bound, and determinant only.',
            'concentration_constant':'11/10 (unchanged)',
            'contour_rule_present':False,
            'blocks':blocks,
            'terminal_intervals':sum(b['terminal_intervals'] for b in blocks),
            'source_sha256':{name:sha(BASE/name) for name in ['verify_direct.cpp','fastiv.hpp','mpbounds.hpp']},
            'executable_sha256':sha(exe),
            'compiler_command':command[:-1]+['<temporary executable>'],
            'original_source_sha256':'7005048f2fe9002634d9906996cc12ee4733ca38002723f25dbf9a8852723710',
            'original_terminal_intervals':8383,
        }
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('blocks','compiler_command')},indent=2))


if __name__ == '__main__':
    main()
