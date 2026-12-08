"""Check the archived complete cover; --run replays either a bin or all bins."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from subprocess import run
import csv, os, re, sys, tempfile

BASE=Path(__file__).resolve().parent
parser=ArgumentParser(description=__doc__)
parser.add_argument('--run',action='store_true',help='compile and run the listed C++ checker')
parser.add_argument('--cxx',default='g++',help='C++17 compiler executable')
parser.add_argument('--degree',type=int)
parser.add_argument('--bin',type=int)
args=parser.parse_args()
if args.bin is not None and args.degree is None:parser.error('--bin requires --degree')
for line in (BASE/'SHA256SUMS').read_text().splitlines():
    digest, name=line.split('  ',1)
    if sha256((BASE/name).read_bytes()).hexdigest()!=digest:raise ValueError(f'Hash mismatch for {name}')
sys.path.insert(0,str(BASE/'sources'))
from corners import corners
rows=list(csv.DictReader((BASE/'manifest.tsv').open(),delimiter='\t'))
degr=sorted({int(row['degree']) for row in rows})
if args.degree is not None and args.degree not in degr:parser.error('requested degree is absent')
pattern=re.compile(r'^(\S+) (\S+) cells (\d+) pass (\d+) fails 0$')
for degree in degr:
    items=[row for row in rows if int(row['degree'])==degree]
    left,*_=corners(degree-1)
    if sorted(int(r['bin']) for r in items)!=list(range(left,32)):raise ValueError(f'incomplete cover for n={degree}')
    ct=lt=0
    for r in items:
        m=pattern.fullmatch(r['certificate']);k=int(r['bin'])
        if m is None or Fraction(m[1])!=Fraction(k,32) or Fraction(m[2])!=Fraction(k+1,32):raise ValueError(r)
        if r['certificate'] not in (BASE/'transcripts'/r['source']).read_text().splitlines():raise ValueError(r)
        c,l=int(m[3]),int(m[4]);ct+=c;lt+=l
        if c!=2*l-1:raise ValueError(r)
    print(f'n={degree}: analytic interval [0,{left}/32], {len(items)} dyadic bins, {ct} nodes, {lt} certified leaves.',flush=True)
if args.run:
    selected=[r for r in rows if (args.degree is None or int(r['degree'])==args.degree) and (args.bin is None or int(r['bin'])==args.bin)]
    if not selected:parser.error('requested bin is absent')
    with tempfile.TemporaryDirectory() as temp:
        compiler=[args.cxx]
        if Path(args.cxx).stem.lower()=='zig':compiler.append('c++')
        programs={}
        for src in sorted({r['checker'] for r in selected}):
            exe=Path(temp)/(Path(src).stem+('.exe' if os.name=='nt' else ''))
            flags=['-O3','-std=c++17','-ffp-contract=off','-mavx512f']
            run([*compiler,*flags,str(BASE/'sources'/src),'-o',str(exe),*(['-lmpfr'] if src=='tightfast.cpp' else [])],check=True)
            programs[src]=exe
        for r in selected:
            n,k=int(r['degree']),int(r['bin']);env={**os.environ,'ORDER_N':str(n-1)}
            cmd=[str(programs[r['checker']]),r['max_depth'],r['T'],r['D'],str(k/32),str((k+1)/32)]
            proc=run(cmd,env=env,check=True,capture_output=True,text=True)
            label=' '.join(r['certificate'].split()[:2]);line=label+' '+proc.stdout.strip()
            if proc.stderr or line!=r['certificate']:raise ValueError((r,line,proc.stderr))
            print(f'n={n}, bin={k}: {line}',flush=True)
