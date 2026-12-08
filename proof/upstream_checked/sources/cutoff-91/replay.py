"""Recompute the exact covering recorded in middle.json and boundary.json."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse,collections,math,json,subprocess
root=Path(__file__).resolve().parent
def run(region,jobs,only):
 src=root/(region+'.json');rows=json.loads(src.read_text())
 if region=='middle':
  expected={(k,j)for k in range(15,61) for j in range(31) if k*j<1024};nc=2
 else:expected={(i,j,k)for i in range(6)for j in range(15)for k in range(10)};nc=3
 assert len(rows)==len(expected) and {tuple(r[:nc]) for r in rows}==expected
 print(region,len(rows),dict(collections.Counter(r[nc]for r in rows)),flush=True)
 if only:return
 exes={r[nc]for r in rows}
 if 'fragment' in exes:
  frows=json.loads((root/'fragments.json').read_text());frag={tuple(r[:4]):r[4:]for r in frows}
  exes.remove('fragment');exes.update(v[0] for v in frag.values())
 for exe in exes:
  subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(root/(exe+'.cpp')),'-o',str(root/(exe+'-replay'))],check=True)
 def one(r):
  if region=='middle':
   k,j,exe,pan,dep,lim,lo,hi=r
   if exe=='fragment':
    for i in range(4):
     for h in range(4):
      child,pp,ss,dd,ll=frag[(k,j,i,h)];al=(4*k+i)/256;au=(4*k+i+1)/256;dl=(4*j+h)/64;du=(4*j+h+1)/64
      aa=[k,j,lo,hi,pp,ss,dd,ll,al,au,dl,du] if child in ('angleKa80','angerestr') else [k,j,0,pp,dd,0,f'{1/math.sqrt(lo)+1e-10:.12f}',f'{1/math.sqrt(hi)-1e-10:.12f}',al,au,ll,dl,du]
      out=subprocess.run([str(root/(child+'-replay')),*map(str,aa)],capture_output=True,text=True,check=True)
      assert not out.stderr and out.stdout.rstrip().endswith('open 0' if child in ('angleKa80','angerestr') else 'open=0')
    return
   args=([k,j,lo,hi,pan,10,dep,lim] if exe=='angleK80' else [k,j,0,pan,dep,0,f'{1/math.sqrt(lo)+1e-10:.12f}',f'{1/math.sqrt(hi)-1e-10:.12f}',.24,.94,lim])
  else:
   i,j,k,exe,pan,nsub,dep,lim,lo,hi=r
   a=[.94,.95,.965,.98,.99,.995,1];y=[0,.022,.025,.028,.033,.04,.055,.08,.12,.17,.24,.35,.50,.72,.9,1];m=[0,.25,.5,.7,.82,.9,.95,.978,.987421,.993,1]
   args=[a[i],a[i+1],lo,hi,y[j],y[j+1],m[k],m[k+1],pan,nsub,dep,lim]
  p=subprocess.run([str(root/(exe+'-replay')),*map(str,args)],capture_output=True,text=True,check=True)
  assert not p.stderr and (p.stdout.rstrip().endswith('open=0') if region=='middle' and exe!='angleK80' else p.stdout.rstrip().endswith('open 0')),r
 with ThreadPoolExecutor(jobs) as ex:
  for _ in ex.map(one,rows):pass
 print(region,'verified',len(rows),flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('region',choices=['all','middle','boundary']);ap.add_argument('--jobs',type=int,default=2);ap.add_argument('--cover-only',action='store_true');o=ap.parse_args()
 for reg in (['middle','boundary'] if o.region=='all' else [o.region]):run(reg,o.jobs,o.cover_only)
 if not o.cover_only:
  for cmd in [['smallGverify.py','80','99'],['sharpdom.py','80','100','2']]:
   subprocess.run(['python3',str(root/cmd[0]),*cmd[1:]],check=True)
