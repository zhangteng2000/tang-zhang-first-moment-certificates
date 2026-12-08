"""Recompute the N=200--250 unrestricted proof, optionally filtered by region."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter
import argparse,json, math, subprocess
root=Path(__file__).resolve().parent

def cover(region):
 f=root/('middle.json' if region=='middle' else 'boundary.json')
 cases=json.loads(f.read_text())
 if region=='middle':
  expected={(k,j) for k in range(15,58) for j in range(31) if k*j<1024}
  actual={(r[0],r[1]) for r in cases}
 else:
  expected={(i,j,k) for i in range(6) for j in range(15) for k in range(10)}
  actual={tuple(r[:3]) for r in cases}
 assert expected==actual and len(expected)==len(cases)
 return cases

def inputs(region,x):
 if region=='middle':
  k,j,exe,panels,depth,limit,ahi=x
  return exe,[k,j,0,panels,depth,0,f'{1/math.sqrt(200)+1e-10:.12f}',f'{1/math.sqrt(250)-1e-10:.12f}',.24,ahi,limit]
 a=[.9,.925,.95,.975,.9875,.994,1]
 y=[0,.018,.021,.024,.028,.033,.04,.055,.08,.12,.17,.24,.35,.50,.72,1]
 m=[0,.25,.5,.7,.82,.9,.95,.978,.987421,.993,1]
 i,j,k,exe,panels,parts,depth,limit=x
 return exe,[a[i],a[i+1],200,250,y[j],y[j+1],m[k],m[k+1],panels,parts,depth,limit]

def run(region,njobs,test):
 cases=cover(region)
 bins={inputs(region,x)[0] for x in cases}
 print(region,len(cases),dict(Counter(inputs(region,x)[0] for x in cases)),flush=True)
 if test:return
 for exe in sorted(bins):
  subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(root/(exe+'.cpp')),'-o',str(root/(exe+'-replay'))],check=True)
 def one(x):
  exe,args=inputs(region,x)
  p=subprocess.run([str(root/(exe+'-replay')),*map(str,args)],capture_output=True,text=True,check=True)
  assert not p.stderr and (p.stdout.rstrip().endswith('open=0') if region=='middle' else p.stdout.rstrip().endswith('open 0')),x
 with ThreadPoolExecutor(njobs) as workers:
  for _ in workers.map(one,cases):pass
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('region',choices=['middle','boundary','all'])
 ap.add_argument('--jobs',type=int,default=2)
 ap.add_argument('--cover-only',action='store_true')
 args=ap.parse_args()
 for region in (['middle','boundary'] if args.region=='all' else [args.region]):run(region,args.jobs,args.cover_only)
 if not args.cover_only:
  for f in ['highverify.py','spikeaudit.py']:subprocess.run(['python3',str(root/f)],check=True)
