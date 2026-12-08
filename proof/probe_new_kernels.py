"""Compare or certify closed parameter boxes with the reflected and contact constraints."""
import argparse,ctypes,hashlib,json,math,os,random
from pathlib import Path
from time import monotonic
import numpy as np
root=Path(__file__).resolve().parent
if os.name=='nt':cookie=os.add_dll_directory(str(root/'proof_deps'/'gmpy2.libs'))
P=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');I=ctypes.c_int
class Kernel:
    def __init__(self,name):
        self.name=name;self.module=ctypes.CDLL(str(root/'baseline'/name))
        self.sha=hashlib.sha256((root/'baseline'/name).read_bytes()).hexdigest()
        self.direct=self.module.tz_direct;self.direct.argtypes=[P,I,I,I,I,P,P];self.direct.restype=I
        self.phase=getattr(self.module,'tz_phasecontact',None)
        if self.phase:self.phase.argtypes=[P,I,I,I,I,I,P];self.phase.restype=I
        self.contact=getattr(self.module,'tz_rightcontact',None)
        if self.contact:self.contact.argtypes=[P,I,I,I,I,I,P];self.contact.restype=I
    def check(self,v,target,g,k,p,mode):
        n,m,a,b,y,z,x,w=v
        if target==[1,1]:lo=hi=1.
        else:
            from outward import I as Interval
            s=Interval(target[0])/target[1];lo,hi=float(s.l),float(s.h)
        data=np.asarray([n,m,a,b,lo,hi,y,z,x,w],dtype=float)
        if mode=='direct':
            times=np.linspace(0,1,p+1)**1.55;times[0]=0.;times[-1]=1.
            out=np.array([np.inf,x,w]);status=self.direct(data,g,k,3,p,times,out)
            detail=None if not np.isfinite(out[0]) else float(out[0])
        else:
            entry=self.phase if mode=='phase+' else self.contact
            if entry is None:raise ValueError(self.name)
            out=np.zeros(8 if mode=='phase+' else 6);status=entry(data,g,k,7,4,int(mode.endswith('+')),out)
            detail=[float(v) if np.isfinite(v) else None for v in out]
        return int(status),detail
def main():
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('--library',default='tag_stable.dll');p.add_argument('--mode',choices=['direct','contact','contact+','phase+'],default='direct')
    p.add_argument('--count',type=int,default=0);p.add_argument('--threshold',type=float,default=0);p.add_argument('--grid',type=int,default=14)
    p.add_argument('--angles',type=int,default=4);p.add_argument('--panels',type=int,default=22);p.add_argument('--shard',type=int,nargs=2,default=[0,1])
    p.add_argument('--target',type=int,nargs=2,default=[1,1]);p.add_argument('--seed',type=int,default=215938);o=p.parse_args()
    kern=Kernel(o.library);jobs=[]
    for f in sorted(o.input.glob('*.jsonl')) if o.input.is_dir() else [o.input]:
        for line in f.read_text().splitlines():
            if line.endswith('}'):
                jobs += [tuple(v[:8]) for v in json.loads(line)['pending'] if v[2]>=o.threshold]
    jobs=sorted(set(jobs));random.Random(o.seed).shuffle(jobs)
    if o.count:jobs=jobs[:o.count]
    o.dest.parent.mkdir(exist_ok=True,parents=True);used=set()
    if o.dest.is_file():
        used={tuple(record['root']) for t in o.dest.read_text().splitlines() if t.endswith('}') and (record:=json.loads(t))}
    for j,box in enumerate(jobs):
        if j%o.shard[1]!=o.shard[0] or box in used:continue
        tic=monotonic();status,detail=kern.check(box,o.target,o.grid,o.angles,o.panels,o.mode)
        meta=dict(target=o.target,algorithm='native-single-box',library=o.library,binary=kern.sha,mode=o.mode,grid=o.grid,angles=o.angles,panels=o.panels)
        if o.mode!='direct':meta.update(arc_panels=7,arc_depth=4,reflection=int(o.mode.endswith('+')))
        row=dict(index=j,band=list(box[:2]),root=box,certified=status==1,pending=[] if status==1 else [box],nodes=1,
                 methods={o.mode:1},settings=meta,status=status,detail=detail,seconds=monotonic()-tic)
        with o.dest.open('a') as out:out.write(json.dumps(row,allow_nan=False)+'\n')
    print('checked',o.dest,flush=True)
if __name__=='__main__':main()
