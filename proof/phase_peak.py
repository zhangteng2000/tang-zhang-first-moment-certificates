"""Directed tests on two signed exceptional critical reciprocals."""
import ctypes
import json
import os
from pathlib import Path
from time import monotonic
from outward import I,decimal_box

root=Path(__file__).resolve().parent
dll_path=root/'proof_deps'/'gmpy2.libs'
cookie=os.add_dll_directory(str(dll_path)) if os.name=='nt' and dll_path.is_dir() else None
lib=ctypes.CDLL(str(root/'baseline'/'peaklib.dll'))
call=lib.tz_peak
call.argtypes=[ctypes.c_int]+[ctypes.c_double]*8+[ctypes.c_int]*4
call.restype=ctypes.c_int

def check(N,a,s,y,x,p=18,q=11,angles=3,panels=24):
    aa=tuple(v for t in (a,s,y,x) for v in (float(t.l),float(t.h)))
    ans=call(N,*aa,p,q,angles,panels)
    if ans<0:return False
    return ans==1

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--all',action='store_true');ap.add_argument('--p',type=int,default=28)
    ap.add_argument('--q',type=int,default=16);ap.add_argument('--angles',type=int,default=4)
    ap.add_argument('--panels',type=int,default=32);opt=ap.parse_args()
    d=lambda v:decimal_box(v,v)
    for ln in (root/'native_frontier.jsonl').read_text().splitlines():
        row=json.loads(ln)
        if row['certified'] and not opt.all:continue
        N,a,y,x=row['input'];t=monotonic()
        ans=check(N,d(a),I(1),d(y),d(x),opt.p,opt.q,opt.angles,opt.panels)
        print(json.dumps(dict(input=row['input'],certified=ans,seconds=monotonic()-t)),flush=True)
