"""Match all weighted integral inputs to the proofs and optionally recompute one shard."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
PROOF=HERE.parent/'proof'
def certificates():
    leaves={}
    for n in range(20,80):
        proof=json.loads((PROOF/'geometry_dags'/f'{n}.json').read_bytes())
        for rule in proof['primitive_rules']:
            r=rule['record']
            if r['settings']['algorithm']!='weighted-angular-rational-1':continue
            key=(tuple(r['root']),r['settings']['panels'])
            old=leaves.setdefault(key,r['rational_certificate'])
            if old!=r['rational_certificate']: raise ValueError(('incompatible interval',key))
    return sorted(leaves.items())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shard',type=int,choices=range(5))
    opts=parser.parse_args()
    roots=certificates()
    if len(roots)!=2993:raise ValueError(('number of certificates',len(roots)))
    if opts.shard is not None:
        sys.path.insert(0,str(PROOF))
        from check_weighted_rational import independent
    checked=0
    for i in range(5):
        expected=roots[i::5]
        items=[json.loads(line) for line in (HERE/f'rational-input-{i}.jsonl').read_text(encoding='utf8').splitlines() if line.strip()]
        if len(items)!=len(expected):raise ValueError(('missing input',i))
        for row,((box,panels),cert) in zip(items,expected):
            if tuple(row['root'])!=box or row['settings']['panels']!=panels or row['rational_certificate']!=cert:
                raise ValueError(('input mismatch',i,box))
            if i==opts.shard:
                bounds=independent(box,2*panels)
                if bounds is None or cert['reason']!='weighted angular integral' or cert['closed'] is not True:raise ValueError(box)
                left,right=bounds
                upper=Fraction(cert['upper_right'],cert['denominator'])
                lower=Fraction(cert['lower_left'],cert['denominator'])
                if not right<=upper<lower<=left:raise ValueError(('non-strict interval or failed enclosure',box))
                checked+=1
    print(json.dumps(dict(matched_to_proofs=len(roots),recomputed=checked,shard=opts.shard)))
if __name__=='__main__':main()
