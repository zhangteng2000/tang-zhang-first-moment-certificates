"""Recompute one indexed dyadic certificate in degrees 10 through 17."""
import argparse, csv, os, subprocess, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',type=int,choices=range(10,18))
    parser.add_argument('k',type=int)
    parser.add_argument('--cxx',default='g++')
    args=parser.parse_args()
    with (ROOT/'index/dyadic.tsv').open(encoding='utf8') as f:
        rows=[r for r in csv.DictReader(f,delimiter='\t') if (int(r['n']),int(r['bin']))==(args.n,args.k)]
    if len(rows)!=1:parser.error('the requested bin is outside this degree cover')
    r=rows[0]; env={**os.environ,'ORDER_N':r['ORDER_N']}
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/('bincheck.exe' if os.name=='nt' else 'bincheck')
        compiler=[args.cxx]+(['c++'] if Path(args.cxx).stem.lower()=='zig' else [])
        subprocess.run([*compiler,'-O3','-std=c++17','-ffp-contract=off',str(ROOT/r['checker']),'-o',str(exe)],check=True)
        cmd=[str(exe),r['depth'],r['time_panels'],r['angle_panels'],str(args.k/32),str((args.k+1)/32)]
        run=subprocess.run(cmd,env=env,check=True,capture_output=True,text=True)
    actual=' '.join(run.stdout.split())
    expected=f"cells {r['nodes']} pass {r['leaves']} fails 0"
    if run.stderr or actual!=expected:raise ValueError((actual,expected,run.stderr))
    print(r['left'],r['right'],actual)
if __name__=='__main__':main()
