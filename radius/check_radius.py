"""Verify the exact degree/radius cover and optionally rerun its interval program."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
RESULT = re.compile(r'RESULT mark<=(\d+)/10000 from (\d+)/10000 N=(\d+)\.\.(\d+) boxes=(\d+) failed=(\d+) overallWorst=([0-9.eE+-]+)')

def decode(lines, args):
    low, high, n0, n1, step = args
    if not (0 < low < high < 10000 and 0 < step <= high-low and 20 <= n0 <= n1 <= 250):
        raise ValueError(('invalid input', args))
    if len(lines) != 1 or (match := RESULT.fullmatch(lines[0])) is None:
        raise ValueError(('incomplete output', args, lines))
    count = ((high-low+step-1)//step) * (n1-n0+1)
    if list(map(int, match.groups()[:6])) != [high, low, n0, n1, count, 0]:
        raise ValueError(('unclosed cell', args, lines))
    score = Fraction(match.group(7))
    if not 0 <= score < 1:
        raise ValueError(('reported upper bound does not certify strict exclusion', args, score))
    return count, score

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',type=Path,help='rerun this compiled finite.cpp program')
    parser.add_argument('--data',type=Path,default=HERE/'radius-trial.jsonl')
    args=parser.parse_args()
    import sys
    if args.binary and sys.platform=='win32':
        sys.path.insert(0,str(HERE.parent/'proof'))
        import release_runtime
    intervals={n:[] for n in range(20,251)}
    totals=[0,0]
    scores=[Fraction(0),Fraction(0)]
    fresh_scores=[Fraction(0),Fraction(0)]
    with args.data.open(encoding='utf-8') as file:
        rows=[json.loads(line) for line in file if line.strip()]
    for row in rows:
        job=row['args']
        count, score=decode(row['output'],job)
        group=int(job[2] >= 80)
        if args.binary:
            result=subprocess.run([str(args.binary.resolve()),*map(str,job)],check=True,text=True,capture_output=True)
            if result.stderr: raise ValueError(result.stderr)
            _, fresh_score=decode(result.stdout.strip().splitlines(),job)
            fresh_scores[group]=max(fresh_scores[group],fresh_score)
        low, high, n0, n1, step=job
        if n0 < 80 <= n1: raise ValueError(job)
        totals[group]+=count
        scores[group]=max(scores[group],score)
        for n in range(n0,n1+1):
            intervals[n].append((Fraction(low,10000),Fraction(high,10000)))
    for n, pieces in intervals.items():
        right=Fraction(1,10)
        for l,h in sorted(pieces):
            if l!=right: raise ValueError(('degree or interval gap/overlap',n,l,right))
            right=h
        if right != (Fraction(1667,5000) if n<80 else Fraction(6,25)):
            raise ValueError(('wrong last endpoint',n,right))
    report=dict(jobs=len(rows),N_20_79=totals[0],N_80_250=totals[1],
                rounded_score_maxima=[float(v) for v in scores],unresolved=0)
    if args.binary:
        report['fresh_rounded_score_maxima']=[float(v) for v in fresh_scores]
    print(json.dumps(report))
if __name__=='__main__':
    main()
