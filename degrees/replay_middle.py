"""Look up or recompute a middle-annulus slab from its local certificate record."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
BANDS=('1000','500','250','upper300','seam300','upper250','seam250')
RECORD=re.compile(r'k=(\d+) j=(\d+) q=0 b=0 nodes=(\d+) leaves=(\d+)/(\d+)/(\d+)/(\d+) open=0')

def commands(row):
    for setting in row['panels_depth'].split(','):
        panels,depth=setting.split('/')
        args=[row['k'],row['j'],'0',panels,depth,'0',row['b_max'],row['b_min'],row['a_min']]
        if Path(row['replay_checker']).stem in {'dualc','charged'}:
            args.append(row['a_max_argument'])
        yield args

def archived(row):
    with (ROOT/row['transcript']).open(encoding='utf8') as f:
        for i,s in enumerate(f,1):
            if i==int(row['line']):return s.strip()
    raise ValueError(('missing transcript line',row))

def fresh(row,exe):
    for parameters in commands(row):
        call=subprocess.run([str(exe),*parameters],capture_output=True,text=True)
        if call.returncode==1:continue
        line=call.stdout.strip()
        m=RECORD.fullmatch(line)
        if call.returncode or call.stderr or not m:
            raise RuntimeError((str(exe),parameters,call.returncode,call.stderr,line))
        k,j,nodes,*counts=map(int,m.groups())
        if (k,j)!=(int(row['k']),int(row['j'])) or nodes!=2*sum(counts)-1:
            raise ValueError(('invalid closed tree',line))
        return line,parameters
    raise RuntimeError(('unclosed slab',row['band'],row['k'],row['j']))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('band',choices=BANDS)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--show',type=int,nargs=2,metavar=('K','J'),help='print the stored result, source and all replay argument vectors')
    group.add_argument('--slab',type=int,nargs=2,metavar=('K','J'),help='recompute one closed slab')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--cxx',default='g++')
    args=parser.parse_args()
    with (ROOT/'index/middle.tsv').open(encoding='utf8') as f:
        rows=[r for r in csv.DictReader(f,delimiter='\t') if r['band']==args.band]
    cell=args.show or args.slab
    if cell is not None:
        rows=[r for r in rows if [int(r['k']),int(r['j'])]==cell]
        if len(rows)!=1:parser.error('this slab is outside the chosen band')
    if args.show:
        row=rows[0]
        print(json.dumps(dict(**row,stored_result=archived(row),argument_vectors=list(commands(row))),indent=2))
        return
    if args.jobs<1:parser.error('--jobs must be positive')
    compiler=[args.cxx]
    if Path(args.cxx).stem.lower()=='zig':compiler.append('c++')
    with tempfile.TemporaryDirectory() as work:
        programs={}
        for src in sorted({r['replay_checker'] for r in rows}):
            exe=Path(work)/(Path(src).stem+('.exe' if os.name=='nt' else ''))
            subprocess.run([*compiler,'-std=c++17','-O3','-ffp-contract=off',str(ROOT/src),'-o',str(exe)],check=True)
            programs[src]=exe
        if args.slab:
            row=rows[0]
            line,used=fresh(row,programs[row['replay_checker']])
            print(json.dumps(dict(source=row['replay_checker'],arguments=used,new_result=line,
                                  stored_file=row['transcript'],stored_line=int(row['line']),
                                  identical_to_stored_line=(line==archived(row))),indent=2))
            return
        output=ROOT/'degrees/root/nov26/verify'/f'replay-{args.band}.log'
        def check(row):
            line,_=fresh(row,programs[row['replay_checker']])
            return line+f"\nEND {row['k']} {row['j']} 0\n"
        with output.open('w',encoding='utf8') as f,ThreadPoolExecutor(args.jobs) as pool:
            for log in pool.map(check,rows):
                f.write(log)
                f.flush()
if __name__=='__main__':main()
