from cert9b import *
from functools import lru_cache
pts = pairtests()
pcs = paircap()
rc = radcap()
rr = rad()[0]
# smallest number of distinct polynomial forms
def cover9(box,sec):
 ends=pcs+pts if sec else pts
 rs=(rc,) if sec else ()
 data=[];bad=[]
 def f(b,lev):
  Xmin,Xmax,Ymin,Ymax=b
  if 7*Ymin**2>=1-Xmin:return
  for j,p in enumerate(rs):
   lo=min(map(min,bern(p,*b)))
   if lo>0:data.append((b, 'rad', j, float(lo)));return
  for j,(p,q) in enumerate(ends):
   v=min(map(min,bern(p,*b)))
   if v<0: continue
   w=min(map(min,bern(q,*b))); 
   if w<0:continue
   data.append((b,'pair',j,float(min(v,w))));return
  if lev>=20:bad.append(b);return
  if lev%2==0:
   m=(Xmin+Xmax)/2;f((Xmin,m,Ymin,Ymax),lev+1);f((m,Xmax,Ymin,Ymax),lev+1)
  else:
   m=(Ymin+Ymax)/2;f((Xmin,Xmax,Ymin,m),lev+1);f((Xmin,Xmax,m,Ymax),lev+1)
 f(box,0);return data,bad
if __name__=='__main__':
 for box,sec in [((R(0),R(3,10),R(0),R(19,50)),True),((R(3,10),R(3,5),R(0),R(19,50)),False)]:
  dat,bad=cover9(box,sec)
  print('box',box,'good',len(dat),'bad',len(bad),'first',bad[:3],flush=True)
  for b,t,j,v in dat:print(tuple(map(str,b)),t,j,round(v,7))
