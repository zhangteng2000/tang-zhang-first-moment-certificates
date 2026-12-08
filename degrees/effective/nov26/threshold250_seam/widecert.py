from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'threshold500'))
from audit import I,loadfn,sqrt
from certificate import cover
def piece(i):
    if i<9:
        lim=['.25','.4','.6','.8','.85','.9','.94','.96','.977','.987421']
        file='pwide'+str(i)+'.json';func='wide';dom=[lim[i],lim[i+1],'0','1']
    elif i==9: file='highwide.json';func='high';dom=['.925','.96','0','1']
    else:file='smallwide.json';func='small';dom=['.925','.96','0','1']
    rows=json.loads((here/file).read_text())
    cover(rows,dom)
    k=loadfn(here/'widesmall.py',['kernel'])['kernel']
    if func=='wide':
        u=loadfn(here/('giant7.py' if i==7 else 'widegiant.py'),['constants'])['constants']
        f=loadfn(here/('wide7.py' if i==7 else 'wider.py'),['Btag','kernel'],{'smallkernel':k,'constants':u})['kernel']
    if func=='high':f=loadfn(here/'high.py',['upper'])['upper']
    delta=1
    for j,r in enumerate(rows):
        args=list(map(I,r))
        v=1-f(*args) if func=='high' else k(*args)[0] if func=='small' else f(*args,True)[0]
        assert v>I('.00010'),(i,j,float(v))
        delta=min(delta,float(v))
    print(i,len(rows),delta,flush=True)
if __name__=='__main__':piece(int(sys.argv[1]))
