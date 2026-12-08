"""Certify continuous sharp boxes with the native scalar and signed-two-factor inequalities."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import ctypes,os
import json
from pathlib import Path
from time import monotonic
from phase_peak import root,check
from outward import I,lower_exp

scalar=ctypes.CDLL(str(root/'baseline'/os.environ.get('TZ_SCALAR_LIBRARY','scalarlib.dll'))).tz_scalar
scalar.argtypes=[ctypes.c_int]+[ctypes.c_double]*8+[ctypes.c_int];scalar.restype=ctypes.c_int


def enclose(N,a,y,x,s=None):
    h=1-a.sq();s=I(1) if s is None else I(s);dl=1-a
    if a.l<=0 or h.l<=0:return x
    low=((1-s)/a).mx((1-h*y)/(2*a))
    large=I(N.h)
    t=1+large*h*(1-a*x/2)
    rhs=I(lower_exp((2*t.log()/large).l))
    low=low.mx((rhs-a.sq()-h.sq()*y)/(2*a*h))
    xr=I(max(x.l,low.l),x.h)
    for _ in range(4):
        if xr.l>xr.h:break
        loss=(h*(y+N*(1-a*xr/2).sq())/3-dl)/a
        xr=I(max(xr.l,(1-loss).l),xr.h)
    return xr


def cover(N,a,y,opt,window=None):
    stats={};pending=[];nodes=0
    def ok(k):stats[k]=stats.get(k,0)+1
    def rec(a,y,x,depth):
        nonlocal nodes
        nodes+=1
        y=I(max(y.l,(I(21)/20).l),y.h)
        a=I(max(a.l,(I(1667)/5000).l),a.h)
        if y.l>y.h or a.l>a.h:ok('prior');return
        if a.l>=1-2.**-40:ok('contact collar');return
        x=enclose(N,a,y,x)
        if x.l>x.h:ok('real trace');return
        data=tuple(float(z) for t in (a,I(1),y,x) for z in (t.l,t.h))
        ans=scalar(N,*data,opt.panels)
        if ans==1:ok('scalar');return
        if y.l>1.6 and (depth<=2 or x.l>.66):
            if check(N,a,I(1),y,x,opt.p,opt.q,0,opt.timepanels):ok('two factors');return
        if depth==0:
            if opt.phase and y.l>1.9 and check(N,a,I(1),y,x,max(17,opt.p),max(12,opt.q),opt.phase,opt.timepanels):
                ok('two factor phases');return
            pending.append([float(a.l),float(a.h),float(y.l),float(y.h),float(x.l),float(x.h)])
            return
        wa=(a.h-a.l)/max(.025,1-a.l)
        wy=(y.h-y.l)/max(.5,y.l-1)
        wx=(x.h-x.l)*3.5
        if wa>max(wy,wx):
            mid=float((a.l+a.h)*.5);rec(I(a.l,mid),y,x,depth-1);rec(I(mid,a.h),y,x,depth-1)
        elif wy>wx:
            mid=float((y.l+y.h)*.5);rec(a,I(y.l,mid),x,depth-1);rec(a,I(mid,y.h),x,depth-1)
        else:
            mid=float((x.l+x.h)*.5);rec(a,y,I(x.l,mid),depth-1);rec(a,y,I(mid,x.h),depth-1)
    x=I(-1,1) if window is None else window
    if a.h==1 and a.l<1-2.**-40:
        aa=sorted(set([float(a.l),float(a.h)]+[1-2.**-k for k in range(5,41) if a.l<1-2.**-k<a.h]))
        for l,r in zip(aa[:-1],aa[1:]):rec(I(l,r),y,x,opt.depth)
    else:rec(a,y,x,opt.depth)
    return dict(certified=not pending,nodes=nodes,methods=stats,pending=pending)


def main():
    p=ArgumentParser();p.add_argument('source',type=Path);p.add_argument('dest',type=Path)
    p.add_argument('first',type=int);p.add_argument('last',type=int);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--depth',type=int,default=6);p.add_argument('--panels',type=int,default=28)
    p.add_argument('--timepanels',type=int,default=16);p.add_argument('--p',type=int,default=8);p.add_argument('--q',type=int,default=6)
    p.add_argument('--phase',type=int,default=0);p.add_argument('--indices',nargs=2,type=int);p.add_argument('--prior',type=Path)
    opt=p.parse_args();opt.dest.mkdir(parents=True,exist_ok=True)
    def job(N):
        path=opt.source/f'{N}.txt'
        if not path.exists():return
        lines=path.read_text().splitlines()
        if not any(t.startswith('status=') for t in lines):return
        gaps=[list(map(float.fromhex,line.split()[2:])) for line in lines if line.startswith('GAP ')]
        path=opt.dest/f'{N}.jsonl'
        done={json.loads(l)['index'] for l in path.read_text().splitlines()} if path.exists() else set()
        prior={}
        if opt.prior and (opt.prior/f'{N}.jsonl').exists():
            prior={r['index']:r for ln in (opt.prior/f'{N}.jsonl').read_text().splitlines() if (r:=json.loads(ln))}
        for i,(al,ah,yl,yh) in enumerate(gaps):
            if i in done or opt.indices and not(opt.indices[0]<=i<=opt.indices[1]):continue
            t=monotonic();R=None
            if i in prior:
                r=prior[i]
                if r['a']!=[al,ah] or r['y']!=[yl,yh]:raise ValueError('prior domain mismatch')
                if r['certified']:
                    R=dict(certified=True,nodes=0,methods={'previous':1},pending=[])
                else:
                    pr=[];M={};nodes=0
                    for lo,hi,xl,xh,*_ in r['pending']:
                        rr=cover(N,I(al,ah),I(lo,hi),opt,I(xl,xh));pr.extend(rr['pending']);nodes+=rr['nodes']
                        for method,num in rr['methods'].items():M[method]=M.get(method,0)+num
                    R=dict(certified=not pr,nodes=nodes,methods=M,pending=pr)
            if R is None:R=cover(N,I(al,ah),I(yl,yh),opt)
            with path.open('a') as h:h.write(json.dumps(dict(index=i,N=N,a=[al,ah],y=[yl,yh],seconds=monotonic()-t,**R))+'\n')
        print(N,len(gaps),flush=True)
    with ThreadPoolExecutor(max_workers=opt.workers) as pool:list(pool.map(job,range(opt.first,opt.last+1)))


if __name__=='__main__':main()
