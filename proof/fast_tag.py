"""Native interval assembly and dual certification on an unsigned Corner mesh."""
from pathlib import Path
import os,ctypes,numpy as np
from outward import I

root=Path(__file__).resolve().parent;dll_path=root/'proof_deps'/'gmpy2.libs'
cookie=os.add_dll_directory(str(dll_path)) if os.name=='nt' and dll_path.is_dir() else None
call=ctypes.CDLL(str(root/'baseline'/os.environ.get('TZ_TAG_LIBRARY','tag_verify.dll'))).tz_tag
point=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
call.argtypes=[ctypes.c_int,ctypes.c_int]+[point]*6+[ctypes.c_int,ctypes.c_int,point,ctypes.POINTER(ctypes.c_double)]
call.restype=ctypes.c_int

def early(N,a,s,y,x,panels=60):
    if not hasattr(early,'entry'):
        binary=root/'baseline'/os.environ.get('TZ_TAG_LIBRARY','tag_radial.dll')
        early.module=ctypes.CDLL(str(binary))
        early.entry=getattr(early.module,'tz_early',None)
        if early.entry:
            early.entry.argtypes=[point,ctypes.c_int,ctypes.POINTER(ctypes.c_double)]
            early.entry.restype=ctypes.c_int
    if early.entry is None:return False,{}
    params=np.asarray([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    score=ctypes.c_double(float('inf'))
    status=early.entry(params,panels,ctypes.byref(score))
    return status==1,dict(method='radial cancellation',excess=score.value)

def direct(N,a,s,y,x,grid,angles,panels,modes):
    binary=str(root/'baseline'/os.environ.get('TZ_TAG_LIBRARY','tag_direct.dll'))
    if not hasattr(direct,'entry'):
        direct.module=ctypes.CDLL(binary);direct.entry=direct.module.tz_direct
        direct.entry.argtypes=[point,ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_int,point,point]
        direct.entry.restype=ctypes.c_int
    pp=np.asarray([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    ts=np.linspace(0,1,panels+1)**1.55;ts[0]=0.;ts[-1]=1.
    out=np.array([np.inf,float(x.l),float(x.h)])
    flags=(1 if 0 in modes else 0)+(2 if 1 in modes else 0)
    status=direct.entry(pp,grid,angles,flags,panels,ts,out)
    if status<0:out[1:]=[float(x.l),float(x.h)]
    return status==1,{'method':'direct support' if out[0]<0 else 'direct tagged derivative',
                      'upper':float(out[0]),'trace':[float(out[1]),float(out[2])]}

def domain(N,a,s,y,x,grid,angles,level=1):
    if not hasattr(domain,'entry'):
        binary=root/'baseline'/os.environ.get('TZ_TAG_LIBRARY','tag_domain.dll')
        domain.module=ctypes.CDLL(str(binary));domain.entry=domain.module.tz_domain
        domain.entry.argtypes=[point,ctypes.c_int,ctypes.c_int,ctypes.c_int,point]
        domain.entry.restype=ctypes.c_int
    params=np.asarray([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    out=np.array([np.inf,float(x.l),float(x.h)])
    status=domain.entry(params,grid,angles,level,out)
    if status<0:out[1:]=[float(x.l),float(x.h)]
    return status==1,[float(out[1]),float(out[2])]

def pick(N,a,s,y,x,grid,angles,level=1):
    if not hasattr(pick,'entry'):
        binary=root/'baseline'/os.environ.get('TZ_TAG_LIBRARY','tag_pick.dll')
        pick.module=ctypes.CDLL(str(binary));pick.entry=pick.module.tz_pick
        pick.entry.argtypes=[point,ctypes.c_int,ctypes.c_int,ctypes.c_int,point]
        pick.entry.restype=ctypes.c_int
    pp=np.asarray([float(v) for t in (N,a,s,y,x) for v in (t.l,t.h)])
    output=np.array([np.inf]);status=pick.entry(pp,grid,angles,level,output)
    return status==1,('moment domain' if output[0]==-2 else 'two-point reflected derivative'),int(status)


def first(o,panels=24,modes=(0,),extra=False):
    if o.empty_mesh:return True,{'method':'native tag support'}
    mats=[np.ascontiguousarray(z,dtype=float) for z in (o.A,o.b,o.r.l,o.v.l,o.logr.h)]
    params=np.asarray([float(v) for t in (o.N,o.a,o.s,o.y,o.x) for v in (t.l,t.h)])
    ts=np.linspace(0,1,panels+1)**1.55;ts[0]=0.;ts[-1]=1.
    out=ctypes.c_double();flags=(1 if 0 in modes else 0)+(2 if 1 in modes else 0)
    status=call(len(o.r.l),len(o.b),params,*mats,flags,panels,ts,ctypes.byref(out))
    if status<0:return False,{'method':'native tag indeterminate','upper':None}
    return bool(status),{'method':'native tagged derivative' if out.value>=0 else 'native tag domain','upper':out.value}


if __name__=='__main__':
    from corner import Corner
    from warm_lp import install
    from green_moments import first as reference
    from time import monotonic
    import argparse,json
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('--count',type=int,default=6);p.add_argument('--grid',type=int,default=18);p.add_argument('--panels',type=int,default=21);p.add_argument('--compare',action='store_true');t=p.parse_args();install()
    for l in t.input.read_text().splitlines()[:t.count]:
        row=json.loads(l)
        if 'params' in row:N,a,aa,y,yy,x,xx=row['params']
        else:
            N,a,y,x=row['input'];aa,yy,xx=a,y,x
        tic=monotonic();o=Corner(N,I(a,aa),I(1),I(y,yy),I(x,xx),t.grid,5)
        t1=monotonic();res=first(o,t.panels,(0,1));t2=monotonic();print('native',N,a,y,x,res,t1-tic,t2-t1,flush=True)
        if t.compare:print('python',reference(o,t.panels,(0,1)),monotonic()-t2,flush=True)
