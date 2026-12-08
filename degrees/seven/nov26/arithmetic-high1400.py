from pathlib import Path
from runpy import run_path
from math import ceil
val=run_path(str(Path(__file__).with_name('arithmetic-high.py')))['val']
for al,au,d,ns in [('.1','.115','3',[14,22,35,65,120,None]),('.115','.15','3',['18.515',22,35,65,120,None]),('.15','.2','3',['31.5',35,65,120,None]),('.2','.3','5.30',[56,65,120,None]),('.3','.475','5.30',[126,None]),('.475','.5','9.22',['315.875',None])]:
    out=[ceil(float(val(al,au,d,n,m,1400).b)*10000+1e-9)/10000 for n,m in zip(ns,ns[1:])]
    assert max(out)<1
    print(al,au,*out)
