"""Check every root box, binary-tree count and return code in the supplied runs."""
import argparse
import re
from pathlib import Path
from fractions import Fraction

BASE = Path(__file__).resolve().parent
ROOT = BASE / 'root' / 'nov26' / 'verify'
FINITE = BASE / 'allrange' / 'nov26'
ROW = re.compile(r'k=(\d+) j=(\d+) q=0 b=0 nodes=(\d+) leaves=(\d+)/(\d+)/(\d+)/(\d+) open=(\d+)')
END = re.compile(r'END (\d+) (\d+) (-?\d+)')

def read_run(path):
    found = {}
    summary = None
    for line in path.read_text().splitlines():
        if line.startswith('OPEN '):
            continue
        result = ROW.fullmatch(line)
        if result:
            if summary is not None:
                raise ValueError(f'{path}: missing return code')
            summary = tuple(map(int, result.groups()))
            continue
        trailer = END.fullmatch(line)
        if not trailer or summary is None:
            raise ValueError(f'{path}: unexpected line {line}')
        k,j,code = map(int,trailer.groups())
        if (k,j)!=summary[:2] or (k,j) in found:
            raise ValueError(f'{path}: wrong or duplicate slab {(k,j)}')
        nodes,*leaves,unresolved = summary[2:]
        if nodes!=2*(sum(leaves)+unresolved)-1 or code!=int(unresolved!=0):
            raise ValueError(f'{path}: inconsistent counts at {(k,j)}')
        found[k,j] = (code==0,nodes,sum(leaves))
        summary = None
    if summary is not None:
        raise ValueError(f'{path}: missing final return code')
    return found

def middle(label, names, k_range, j_range, allow_extra=False):
    expected={(k,j) for k in k_range for j in j_range}
    rows={}
    for name in names:
        additions=read_run(ROOT / (name+'.log'))
        if not allow_extra and not additions.keys()<=expected:
            raise ValueError(f'{name}: unexpected parameter range')
        for key,value in additions.items():
            if key in expected and (key not in rows or not rows[key][0]):
                rows[key]=value
    missing=[p for p in sorted(expected) if p not in rows or not rows[p][0]]
    if missing:
        raise ValueError(f'{label}: uncertified slabs {missing}')
    print(f'{label}: {len(expected)} complete slabs, {sum(x[1] for x in rows.values())} nodes, {sum(x[2] for x in rows.values())} leaves')

def finite(n):
    rows={}
    for text in (FINITE/f'n{n}-certified.out').read_text().splitlines():
        if not text:continue
        match=re.fullmatch(r'(\S+) (\S+) cells (\d+) pass (\d+) fails (\d+)',text)
        if not match:raise ValueError(text)
        l,h,nodes,passed,failed=match.groups()
        k=Fraction(l)*32
        if k.denominator!=1 or Fraction(h)*32!=k+1 or k in rows or int(failed) or int(nodes)!=2*int(passed)-1:
            raise ValueError(text)
        rows[int(k)]=(int(nodes),int(passed))
    start={14:8,15:8,16:7,17:7,18:7}.get(n)
    if start is None or set(rows)!=set(range(start,32)):raise ValueError(f'degree {n}: check endpoints')
    print(f'degree {n}: {len(rows)} bins, {sum(x for x,y in rows.values())} nodes, {sum(y for x,y in rows.values())} leaves')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,default=BASE)
    args=parser.parse_args()
    ROOT=args.base/'root'/'nov26'/'verify'
    FINITE=args.base/'allrange'/'nov26'
    middle('middle, N=1000..3000',['n1000b'],range(6,32),range(29),True)
    middle('middle, N=500..1000',['n500'],range(6,32),range(31))
    middle('middle, N=250..500',['n250','n250retry'],range(6,32),range(31))
    for n in range(14,19):
        if n<=17 or (FINITE/f'n{n}-certified.out').exists():finite(n)
    if (ROOT/'h300r.log').exists():
        middle('larger radii .5..8/10, N=300..500',['h300','h300r'],range(32,52),range(31))
    if (ROOT/'h925r.log').exists():
        middle('remaining seam .8..925/1000, N=300..500',['h300x','h925r'],range(51,60),range(21),True)
    if (ROOT/'h250inside.log').exists():
        middle('larger marked radii, .5..9/10, N=250..300',['h250inside','h250r2'],range(32,58),range(31))
    if (ROOT/'seam250-complete.log').exists():
        middle('remaining seam .9..925/1000, N=250..300',['seam250-complete'],range(57,60),range(19))
    for tag in ['threshold250','threshold250_seam']:
        folder=args.base/'effective'/'nov26'/tag
        if not folder.exists():continue
        last=[]
        for i in range(11):
            rows=(folder/f'log{i}').read_text().splitlines()
            fields=rows[-1].split()
            if len(fields)!=3 or int(fields[0])!=i or int(fields[1])<=0 or Fraction(fields[2])<=0:
                raise ValueError(f'{tag}: incomplete fixed-point check {i}')
            last.append((int(fields[1]),float(fields[2])))
        print(f'{tag}: 11 checked groups, {sum(n for n,x in last)} rectangles, smallest certified excess {min(x for n,x in last):.8g}')
