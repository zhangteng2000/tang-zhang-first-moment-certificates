from bp import *
d=X;s=Y;a=1-d;h=d*(2-d);N=8;be=1+7*s;al=1-s;u=7*s*s
K=sum(R(C(7,j),j+2)*a**(7-j)*(h*al)**j for j in range(8))
I=a*sum(R(C(7,j),j+1)*a**(7-j)*(h*al)**j for j in range(8))+h*be*K
def create(c):
 E=c*d*(a-u)
 G=((1-I)*8*be*(a+R(9,10)*h*be)+E*(8*be-8*E)*8*a*h*K).shift(-2,0)
 F=(1-I).shift(-2,0)
 def rest(z):return (z-P({(0,j):v for (i,j),v in z.items() if i==0})).shift(-1,0)
 return G,rest(G),rest(F)
from math import factorial as fact
def full(c,Nt):
 E=c*d*(a-u);Z=a+h*be
 rect=sum((Z**(Nt-k)*(h*be)**k *sum(R(C(7,j)*fact(j+1)*fact(k),fact(j+k+2))*a**(7-j)*(h*al)**j for j in range(8)) for k in range(Nt+1)),P())
 G=((1-I)*8*be*Z**(1+Nt)+E*(8*be-8*E)*8*a*h*rect).shift(-2,0)
 def rest(z):return (z-P({(0,j):v for (i,j),v in z.items() if i==0})).shift(-1,0)
 return G,rest(G)
