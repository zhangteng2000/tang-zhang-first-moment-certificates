import math as m
# a upper = a*, minimum A on row
def bounds(A,a):
 z=A*A
 q=.3996
 eta=a/(1-a);e=a/(1+a);v=8.515*8/9
 def k(u):return q/(2*(1+eta*u)**2)
 b=.15
 coef=k(b)*(1-b)-e/z
 y=b*coef*z
 early=(1-(1+y)*m.exp(-y))/(coef**2*z)
 out=[]
 for l,r in zip([.15,.30,.45,.60,.75],[.30,.45,.60,.75,.85]):
  g=k(r)
  low=z*g*min(l*(1-l),r*(1-r))
  # integrate exponential of secant of -z g t(1-t)-v*t²+e*t
  # for negative curvature possible use tangent to -v*t² and secant to -z g t(1-t)
  slope=-z*g*(1-r-l)-v*(l+r)+e
  intercept=-(z*g-v)*l*r
  if z*g<v:intercept+= (v-z*g)*(r-l)**2/4
  def prim(t):return m.exp(slope*t+intercept)*(slope*t-1)/slope**2
  out.append((z*(prim(r)-prim(l)),low))
 late=m.exp(e-.85**2*v)/(.85*k(1))
 return [round(x,5) for x in [early,sum(x[0] for x in out),late]],round(y,3),round(min(x[1] for x in out),3), 'total',round(early+sum(x[0] for x in out)+late+a+.001,4)
for A,a in [(10,.16),(16,.32),(32,.5),(10,.2),(20,.5),(10,.15),(15,.25),(25,.5),(8,.16),(9,.16),(8,.1)]:
 print(A,a,bounds(A,a))
