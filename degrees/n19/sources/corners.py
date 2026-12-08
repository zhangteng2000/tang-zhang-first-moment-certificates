"""Exact rational bounds for the two analytic neighborhoods of the parameter box."""
from fractions import Fraction as F
from math import comb, isqrt
import sys

def root_ceiling(x, scale):
    z = x * scale**2
    v = isqrt(z.numerator // z.denominator)
    return F(v if v*v*z.denominator == z.numerator else v+1, scale)

def corners(N):
    n = N+1
    M = F(1,200)
    U = F(1,10)
    a = 1-M
    H = -F(N,2)+F(comb(N,2),3)+2/(2-M)*sum(F(comb(N,j),j+1)*M**(j-2) for j in range(3,N+1))
    K = N*a*(1+a)*a**N/(2*(1+N*M)**2)
    B = N*(1-a*a)/a
    for i in range(1, 2000):
        E=F(i,10)
        if E*K*(1-B*E*M/2)>H:
            break
    else:
        raise ArithmeticError('this regular corner needs smaller delta')
    D = root_ceiling(M**2+2*E*M,100)
    y = root_ceiling(U+2*E*M,100)
    c2sq=F(1,(N-1)**2); c3sq=F(4,(N-2)**2*(N-1))
    coefs=[root_ceiling(c2sq if j==2 else c3sq if j==3 else F(N**N, (j**j)*(N-j)**(N-j)*comb(N,j)**2),10**4) for j in range(2,N+1)]
    C = sum(coefs[j-2]*y**(j-2)*sum(comb(k,j)*D**(k-j) for k in range(j,N+1)) for j in range(2,N+1))
    assert C < F(1,2) and 2*(1+root_ceiling((N-1)*U,100))+N*U<=N and (M+2*E)**n*M**(n-2)<1
    start = max(k for k in range(0,17) if (1+F(k,32)-F(k,32)**2)**n < n*(1-F(k,32)**2))
    return start,E,D,y,F((C*1000).__ceil__(),1000)

if __name__ == '__main__':
    for n in map(int,sys.argv[1:]):
        k,E,D,y,C=corners(n-1)
        print(f'{n}  a≤{k}/32, e≤{E}δ, D≤{D}, sqrt(V)≤{y}, centered multiplier≤{C}')
