from cert9a import *
from boxcheck import *
from itertools import product
one=P({(0,0):1});u=7*s*s;e=R(7,8)*d*(a-u);N=8;n=9
def mul(x,y):
 z=[P() for i in range(len(x)+len(y)-1)]
 for i,f in enumerate(x):
  for j,g in enumerate(y):z[i+j]+=f*g
 return z
def powt(x,k):
 p=[one]
 for j in range(k):p=mul(p,x)
 return p
def integ(p,r=0,l=R(0),h=R(1)):return sum((v*(h**(j+r+1)-l**(j+r+1))/R(j+r+1) for j,v in enumerate(p)),P())
def sc(p,c):return [z*c for z in p]
V=[one,-2*a,a*a*(1+u)];Ve=[one,-2*a+2*a*e,a*a*(1+u)]
AM=sc(powt(Ve,3),R(4,3)**3)
C_lo=mul(powt([one,-a/2],6),powt([one,R(32,3)*a*e],3));C_hi=mul(powt([one,-R(27,100)*a],6),powt([one,R(32,3)*a*e],3))
F0=(d*d+2*a*e+a*a*u)**4
Pmax=(1+7*s)*(1-s)**7
D2=d*d+2*a*e
def getJ(ml,mh,flo=False):
 m=R(2,5);T=[R(0),m,ml,mh,R(1)]; L=[C_lo if flo else AM,AM, C_hi,AM]
 return 8*a*a*sum(integ(poly,1,l,h) for poly,l,h in zip(L,T,T[1:]))
def pairtests():
 out=[]
 for J in [8*a*a*integ(AM,1),getJ(R(3,4),R(1)),getJ(R(3,5),R(1),True)]:
  for y in [R(1,3),R(2,3)]:
   for f in [F0,Pmax]:
    Du=(D2+y*y)/(2*y)
    out.append(tuple(1-a*(1-z)*Pmax-(u+2*z)*J-Du*f for z in [0,e]))
 return out
def rad():
 p=a/2
 def W(k):return sum(2*(-1)**j*sum(C(n,i)*p**i*(1-p)**(n-i) for i in range(j+1,n+1))-a*R(C(N,j),2**N) for j in range(k+1))
 c2=1-R(4,7)*u;del2=R(8,7)*u*(1-2*s)
 base=W(8)*c2+W(1)*(1-c2)+(W(2)-W(8))*del2
 # N-1=7 surviving; replace x^{7/2} by (x^3+x^4)/2
 AMv=sc(V,R(8,7))
 ert1=9*8*a*e*(integ(powt(AMv,3),1,R(1,4))+integ(powt(AMv,4),1,R(1,4)))/2
 # exact interpolation conditional average of (V+2atz e)^3. 
 integ2=sum(R(2*C(3,j),(j+1)*(j+2))*(2*a*e)**j*integ(powt(V,3-j),2+j) for j in range(4))
 ert2=9*8*7*a*a*e*R(4,3)**3*integ2
 return base-a*(ert1+ert2),[W(j)-W(8) for j in [3,5,7]],W(2)-W(8)
if __name__=='__main__':
 import numpy as np
 from scipy.optimize import differential_evolution as DE
 ts=pairtests();gg=rad()[0]
 def fun(p):
  deg=max(i for i,j in p),max(j for i,j in p);A=np.zeros((deg[0]+1,deg[1]+1))
  for (i,j),v in p.items():A[i,j]=float(v)
  return lambda d,s:np.polynomial.polynomial.polyval2d(d,s,A)
 fs=[(fun(z),fun(y)) for z,y in ts];g=fun(gg)
 def val(x):
  dd,ss=x
  if 7*ss*ss>1-dd:return .2+7*ss*ss-(1-dd)
  return max(max(min(f(dd,ss),h(dd,ss)) for f,h in fs),g(dd,ss))
 for area in [[(.001,.6),(.15,.38)],[(0,.6),(0,.15)]]:
  res=DE(val,area,tol=.001);print(res.fun,res.x,flush=True)
def capped(k,r,ent,ang):
 # for a>=7/10; upper in each retained interval.
 x=[0,a];T=[0,R(3,10),R(17,20),R(23,25),R(1)]
 low=powt([one,-a/2],k)
 spike=mul(powt([one,-a/2],k-1),[-one,R(9,2)*a])
 def angular(f,x,early):
  if ent==0:return integ(f,r,*x)
  c=(R(2*N,k)*R(400,289) if early else R(8*N,k))
  return sum(C(k//2,j)*(c*a*e)**j*(R(2,(j+1)*(j+2)) if ang else 1)*integ(f,r+j,*x) for j in range(k//2+1))
 early=angular(low,(T[0],T[1]),True)
 late=angular(spike,(T[2],T[3]),False)+R(9,7)*angular(spike,(T[3],T[4]),False)
 return early,late
def paircap():
 EAR,LAT=capped(6,1,1,False)
 J=N*a*a*(EAR+integ(AM,1,R(3,10),R(17,20))+LAT)
 out=[]
 for y in [R(1,3),R(2,3)]:
  for f in [F0,Pmax]:
   Du=(D2+y*y)/(2*y)
   out.append(tuple(1-a*(1-z)*Pmax-(u+2*z)*J-Du*f for z in [0,e]))
 return out
def radcap():
 basic,_,_=rad()
 p=a/2
 def W(k):return sum(2*(-1)**j*sum(C(n,i)*p**i*(1-p)**(n-i) for i in range(j+1,n+1))-a*R(C(N,j),2**N) for j in range(k+1))
 c2=1-R(4,7)*u;del2=R(8,7)*u*(1-2*s);base=W(8)*c2+W(1)*(1-c2)+(W(2)-W(8))*del2
 af=sc(V,R(8,7));_,l1=capped(7,1,0,False)
 e1=9*8*a*e*((integ(powt(af,3),1,R(1,4),R(17,20))+integ(powt(af,4),1,R(1,4),R(17,20)))/2+l1)
 E2,L2=capped(6,2,1,True)
 I2=sum(R(2*C(3,j),(j+1)*(j+2))*(2*a*e)**j*integ(powt(V,3-j),2+j,R(3,10),R(17,20)) for j in range(4))
 e2=9*8*7*a*a*e*(E2+R(4,3)**3*I2+L2)
 return base-a*(e1+e2)
