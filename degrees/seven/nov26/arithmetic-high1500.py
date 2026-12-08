from pathlib import Path
from runpy import run_path
from math import ceil
val=run_path(str(Path(__file__).with_name('arithmetic-high.py')))['val']
for al,au,d,ns in [('.1','.115','3',[15,22,35,65,120,None]),('.115','.15','3',['19.8375',22,35,65,120,None]),('.15','.2','3',['33.75',35,65,120,None]),('.2','.3','5.30',[60,65,120,None]),('.3','.475','5.30',[135,None]),('.475','.5','9.22',['338.4375',None])]:
    out=[ceil(float(val(al,au,d,n,m,1500).b)*10000+1e-9)/10000 for n,m in zip(ns,ns[1:])]
    assert max(out)<1
    print(al,au,*out)
