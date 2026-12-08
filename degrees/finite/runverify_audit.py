import os,sys,subprocess,concurrent.futures
from fractions import Fraction
exe,N,depth,nt,nd,*rest=sys.argv[1:]
def work(k):
 a,b=Fraction(k,32),Fraction(k+1,32)
 proc=subprocess.run([exe,depth,nt,nd,str(float(a)),str(float(b))],env={**os.environ,'ORDER_N':N},capture_output=True,text=True)
 if proc.returncode or proc.stderr: raise ValueError((k,proc.returncode,proc.stderr))
 out=proc.stdout
 return str(a)+' '+str(b)+' '+out
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 for line in pool.map(work,map(int,rest) if rest else range(8,32)):print(line,flush=True)
