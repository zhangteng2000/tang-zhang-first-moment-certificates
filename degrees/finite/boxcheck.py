from bp import *
def cover(polys,box,maxdepth=20,filter_=None):
 leaves=[]
 def go(b,dep):
  if filter_ is not None and filter_(b): leaves.append((b,-1,0));return
  for j,p in enumerate(polys):
   v=min(map(min,bern(p,*b)))
   if v>=0:leaves.append((b,j,float(v)));return
  if not dep:raise ValueError((b,j,float(v)))
  x,y,z,t=b
  if (maxdepth-dep)%2:
   m=(z+t)/2;go((x,y,z,m),dep-1);go((x,y,m,t),dep-1)
  else:
   m=(x+y)/2;go((x,m,z,t),dep-1);go((m,y,z,t),dep-1)
 go(box,maxdepth);return leaves
