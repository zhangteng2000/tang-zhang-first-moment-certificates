"""Recompute the unrestricted 150<=N<=200 certificate."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter
import argparse,json, math, subprocess
root=Path(__file__).resolve().parent
def cases(region):
 if region=='middle':return sorted((k,j) for k in range(15,61) for j in range(31) if k*j<1024)
 out=json.loads((root/'boundary.json').read_text())
 assert len(out)==900 and {tuple(r[:3]) for r in out}=={(i,j,k) for i in range(6) for j in range(15) for k in range(10)}
 return out
def run(region,jobs,only):
 rows=cases(region);print(region,len(rows),flush=True)
 if only:return
 ev={}
 use=root/'middle.json'
 if region=='middle' and use.exists():
  stats=json.loads(use.read_text());ev={tuple(s[:2]):s[2:] for s in stats}
  assert len(ev)==len(rows) and set(ev)==set(rows)
 mids=[('mid10',56,34,15000),('mid10',80,35,48000),('mid8',96,35,45000),('mid4',96,35,40000),('mid3',80,35,40000)]
 exes=({s[0] for s in ev.values()}if ev else {s[0] for s in mids}) if region=='middle' else {r[3] for r in rows}
 for exe in exes:subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(root/(exe+'.cpp')),'-o',str(root/(exe+'-replay'))],check=True)
 def one(x):
  if region=='boundary':
   a=[.94,.95,.965,.98,.99,.995,1];y=[0,.022,.025,.028,.033,.04,.055,.08,.12,.17,.24,.35,.50,.72,.9,1];m=[0,.25,.5,.7,.82,.9,.95,.978,.987421,.993,1]
   i,j,k,exe,pan,sub,dep,lim=x;args=[a[i],a[i+1],150,200,y[j],y[j+1],m[k],m[k+1],pan,sub,dep,lim]
   p=subprocess.run([str(root/(exe+'-replay')),*map(str,args)],capture_output=True,text=True,check=True)
   assert not p.stderr and p.stdout.rstrip().endswith('open 0'),x
   return x
  k,j=x
  for exe,pan,dep,lim in ([ev[(k,j)]] if ev else mids):
   args=[k,j,0,pan,dep,0,f'{1/math.sqrt(150)+1e-10:.12f}',f'{1/math.sqrt(200)-1e-10:.12f}',.24,.94,lim]
   p=subprocess.run([str(root/(exe+'-replay')),*map(str,args)],capture_output=True,text=True)
   if p.returncode==0 and not p.stderr and p.stdout.rstrip().endswith('open=0'):return [k,j,exe,pan,dep,lim]
  raise ValueError((k,j))
 with ThreadPoolExecutor(jobs) as pool: actual=list(pool.map(one,rows))
 if region=='middle' and not ev:use.write_text(json.dumps(sorted(actual),separators=(',',':')))
 print(region,'verified',len(actual),flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('region',choices=['middle','boundary','all']);ap.add_argument('--jobs',type=int,default=2);ap.add_argument('--cover-only',action='store_true');o=ap.parse_args()
 for region in (['middle','boundary'] if o.region=='all' else [o.region]):run(region,o.jobs,o.cover_only)
 if not o.cover_only:
  for f in ['smallcheck.py','domaudit.py']:subprocess.run(['python3',str(root/f)],check=True)
  subprocess.run(['python3',str(root/'sharpdom.py'),'150','200','10'],check=True)
