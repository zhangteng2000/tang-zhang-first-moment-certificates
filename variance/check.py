"""Verify the complete second-moment rectangle subdivision, optionally rerunning it."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
def verify(binary=None):
    report=json.loads((HERE/'intervals.json').read_text(encoding='utf-8'))
    if hashlib.sha256((HERE/'verify.cpp').read_bytes()).hexdigest()!=report['source_sha256']:
        raise ValueError('wrong verifier')
    expected=19
    leaves=0
    for block in report['blocks']:
        lo,hi=block['N']
        if lo!=expected or hi<lo: raise ValueError(('degree range',block['N']))
        expected=hi+1
        lines=block['transcript']
        if len(lines)!=8: raise ValueError('incomplete radius range')
        last=0
        for k,line in enumerate(lines,1):
            m=re.fullmatch(r'a (\d+)/8 closed (\d+) open 0',line)
            if not m or int(m[1])!=k or int(m[2])<=last:
                raise ValueError(('invalid closed subdivision',line))
            last=int(m[2])
        if last!=block['leaves']: raise ValueError(('leaf count',lo,hi))
        leaves+=last
        if binary:
            result=subprocess.run([str(binary.resolve()),str(lo),str(hi),'112','22'],
                                  text=True,capture_output=True,check=True)
            if lines!=result.stdout.splitlines() or result.stderr:
                raise ValueError(('different interval calculation',lo,hi))
    if expected!=100 or leaves!=8383 or leaves!=report['terminal_intervals']:
        raise ValueError('incomplete result')
    print(json.dumps(dict(degree_variables=[19,99],terminal_rectangles=leaves,recomputed=bool(binary))))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',type=Path)
    opt=parser.parse_args()
    if opt.binary and sys.platform=='win32':
        sys.path.insert(0,str(HERE.parent/'proof'))
        import release_runtime
    verify(opt.binary)
