"""Standard tensor Bernstein arithmetic for exact bivariate sign certificates."""
from math import comb as C
from fractions import Fraction as R
from collections import defaultdict
from functools import lru_cache
try:
 from gmpy2 import mpq as R
except ImportError:pass
import itertools
class P(dict):
 def __add__(p,q):
  if not isinstance(q,P):q=P({(0,0):q})
  d=P(p)
  for k,v in q.items():d[k]=d.get(k,0)+v
  return P({k:v for k,v in d.items() if v})
 __radd__=__add__
 def __neg__(p):return P({k:-v for k,v in p.items()})
 def __sub__(p,q):return p+(-q)
 def __rsub__(p,q):return (-p)+q
 def __mul__(p,q):
  if not isinstance(q,P):return P({k:v*q for k,v in p.items() if v*q})
  d=defaultdict(int)
  for (i,j),x in p.items():
   for (u,v),y in q.items():d[i+u,j+v]+=x*y
  return P({k:v for k,v in d.items() if v})
 __rmul__=__mul__
 def __pow__(p,k):
  if k==0:return P({(0,0):1})
  if k==1:return p
  q=p**(k//2);return (q*q)*p if k%2 else q*q
 def __truediv__(p,x):return p*(R(1)/x)
 def shift(p,i,j):
  assert all(k+i>=0 and l+j>=0 for k,l in p)
  return P({(k+i,l+j):v for (k,l),v in p.items()})
X=P({(1,0):1});Y=P({(0,1):1})

def transform(p,x,y):
 px={i:x**i for i,j in p.keys()};py={j:y**j for i,j in p.keys()};return sum((v*px[i]*py[j] for (i,j),v in p.items()),P())

def matrix(n,L,H):
 # Bernstein coeffs of x^i on [L,H], row k; homogeneous expansion implementation
 return [[sum(R(C(k,l)*C(i,l),C(n,l))*L**(i-l)*(H-L)**l for l in range(min(i,k)+1)) for i in range(n+1)] for k in range(n+1)]
def bern(p,L,H,A,B):
 n=max(i for i,j in p);m=max(j for i,j in p);Xb=matrix(n,L,H);Yb=matrix(m,A,B)
 Q=[[sum(Xb[k][i]*p.get((i,j),0) for i in range(n+1)) for j in range(m+1)] for k in range(n+1)]
 return [[sum(Q[k][j]*Yb[l][j] for j in range(m+1)) for l in range(m+1)] for k in range(n+1)]
