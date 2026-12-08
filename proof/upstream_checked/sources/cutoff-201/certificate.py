"""Read a fixed cover. Validate its geometry separately from its integral inequalities."""
import json
from pathlib import Path
from fractions import Fraction as F
from audit import I,loadfn
here=Path(__file__).resolve().parent
def cover(rects,root):
    a,b,c,d=map(F,root)
    rs=[tuple(map(F,r)) for r in rects]
    xs=sorted({a,b}|{x for r in rs for x in r[:2]})
    for x,y in zip(xs,xs[1:]):
        if x<a or y>b:raise ValueError('horizontal overflow')
        seg=sorted((u,v) for l,h,u,v in rs if l<=x<y<=h)
        assert seg and seg[0][0]==c and seg[-1][1]==d
        assert all(u<v for u,v in seg) and all(v==z for (_,v),(z,_) in zip(seg,seg[1:]))
def run():
    rows=json.loads((here/'cover.json').read_text())
    for key,file,func,extra,root in [
        ('high','high','upper',[],['.5','1','0','1']),
        ('small','small','kernel',[],['.5','1','0','1']),
        ('pair','pair','vals',['Btag'],['.25','.9','0','.52'])]:
        cover(rows[key],root)
        fn=loadfn(here/(file+'.py'),[func]+extra)[func]
        delta=1
        for i,r in enumerate(rows[key]):
            result=fn(*[I(x) for x in r])
            rr=1-result if key=='high' else result[0]
            assert rr>I('0.0009'),(key,i,float(rr))
            delta=min(delta,float(rr))
        print(key,len(rows[key]),delta,flush=True)
    fn=loadfn(here/'giant.py',['constants'])['constants']
    pair=loadfn(here/'density.py',['pair'])['pair']
    from audit import sqrt,mx
    tabs={'strong':['.01','.014','.024','.04','.055'],
          'density':['.055','.06','.065','.07','.08','.09','.105','.125','.1375','.15','.16','.17','.18','.19']}
    for key,ends in tabs.items():
        delta=1
        for l,h in zip(ends,ends[1:]):
            b,c=I(l),I(h); cc=fn(b,c)
            if key=='strong':
                v=cc[4]-cc[5]
            else:
                H=cc[0]; a=mx(I('.977'),1-1/(sqrt(1-c)*H))
                v,w=pair(sqrt(1-c),sqrt(1-b),H,a); v-=w
                assert sqrt(1-8/(a*H))>I('.93')
            assert v>I('.0002'),(key,l,h,float(v))
            delta=min(delta,float(v))
        print(key,len(ends)-1,delta,flush=True)
if __name__=='__main__':run()
