"""Verify exact original inputs, closed boundary coverage, and two rational tests."""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json
from boundary_rational import check
HERE=Path(__file__).resolve().parent

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--proof',type=Path,help='Original supplement/proof, for exact input provenance')
 p.add_argument('--output',type=Path);o=p.parse_args()
 if not __debug__:raise RuntimeError('Do not disable assertions with python -O')
 rows=json.loads((HERE/'collar_inputs.json').read_text())
 assert len(rows)==409
 for r in rows:
  assert type(r['N']) is int and 20<=r['N']<=79
  assert type(r['exponent']) is int and 12<=r['exponent']<=18
  assert len(r['s'])==2 and F(r['s'][0])<=F(r['s'][1])
 for N in range(20,80):
  edge=F(21,20)
  bands=sorted((r for r in rows if r['N']==N),key=lambda r:F(r['s'][0]))
  assert bands
  for r in bands:
   lo,hi=map(F,r['s']);assert lo<=edge
   edge=max(edge,hi)
  assert edge>=1+F(N-1,4)
 source_sha=None
 if o.proof:
  file=o.proof/'collar_combined2.jsonl';raw=file.read_bytes();original=[]
  source_sha=hashlib.sha256(raw).hexdigest()
  for line in raw.decode().splitlines():
   r=json.loads(line)
   for N in range(r['N'][0],r['N'][1]+1):
    original.append((N,*map(F,r['Y']),r['exponent']))
  actual=[(r['N'],*map(F,r['s']),r['exponent']) for r in rows]
  assert sorted(original)==sorted(actual)
 result=check(rows)
 assert result['boxes']==result['passed']==409 and not result['failed_indices']
 result.update(closed_degree_moment_coverage=True,original_source_sha256=source_sha)
 encoded=json.dumps(result,indent=2)+'\n'
 if o.output:o.output.write_text(encoded)
 print(encoded,end='')

if __name__=='__main__':main()
