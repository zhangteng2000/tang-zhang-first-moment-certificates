"""Apply the stable reflected variance inequality to disjoint integer degrees and real strata."""
import argparse,ctypes,hashlib,json,math,os
from collections import Counter
from pathlib import Path
from time import monotonic
import numpy as np
from outward import I
from coverage_geometry import condensed
root=Path(__file__).resolve().parent
if os.name=='nt':cookie=os.add_dll_directory(str(root/'proof_deps'/'gmpy2.libs'))
P=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
binary=root/'baseline'/'variance_trace.dll';library=ctypes.CDLL(str(binary))
native=library.tz_variance_trace;native.argtypes=[P,ctypes.c_int,P];native.restype=ctypes.c_int

def clip(n,m,a,b,y,z,x,w,s,rounds=4):
    v=np.asarray([n,m,a,b,float(s.l),float(s.h),y,z,x,w],dtype=float);out=np.zeros(4)
    status=native(v,rounds,out)
    if status==1:return None
    if status<0:return n,m,a,b,y,z,x,w
    return n,m,a,b,float(out[0]),float(out[1]),float(out[2]),float(out[3])

def refine(box,s,levels):
    first=clip(*box,s)
    if first is None:return [],1
    n,m,a,b,y,z,x,w=first
    # Keep the expensive output compact outside the collar.
    if a<.84 or levels==0:return [first],1
    todo=[];nodes=1
    for k in range(n,m+1):
        edges=[a,b];ys=[y,z]
        if levels>=2 and a>.94 and b>a and (1-a+2**-21)/(1-b+2**-21)>1.28:
            edges.insert(1,1+2**-21-math.sqrt((1-a+2**-21)*(1-b+2**-21)))
        if levels>=3 and z-y>.24:ys.insert(1,(y+z)/2)
        for l,h in zip(edges,edges[1:]):
            for u,v in zip(ys,ys[1:]):
                narrowed=clip(k,k,l,h,u,v,x,w,s);nodes+=1
                if narrowed is not None:todo.append(narrowed)
    return list(condensed(todo)),nodes
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('--target',type=int,nargs=2,default=[1,1]);p.add_argument('--levels',type=int,default=3);o=p.parse_args()
    s=I(1) if o.target==[1,1] else I(o.target[0])/o.target[1]
    o.dest.mkdir(parents=True,exist_ok=True);sha=hashlib.sha256(binary.read_bytes()).hexdigest()
    for f in sorted(o.input.glob('*.jsonl')):
        jobs=[tuple(v[:8]) for line in f.read_text().splitlines() if line.endswith('}') for v in json.loads(line)['pending']]
        dest=o.dest/f.name;known=set()
        if dest.is_file():known={r['index'] for line in dest.read_text().splitlines() if line.endswith('}') and (r:=json.loads(line))}
        count=0
        with dest.open('a') as out:
            for i,box in enumerate(jobs):
                if i in known:continue
                now=monotonic();pending,nodes=refine(box,s,o.levels)
                if pending==[box]:continue
                row=dict(index=i,root=box,band=list(box[:2]),certified=not pending,pending=pending,nodes=nodes,
                         methods={'reflected variance':nodes},settings=dict(target=o.target,algorithm='reflected-variance',
                         levels=o.levels,binary=sha),seconds=monotonic()-now)
                out.write(json.dumps(row)+'\n');count+=not pending
        print(f.name,len(jobs),count,flush=True)
