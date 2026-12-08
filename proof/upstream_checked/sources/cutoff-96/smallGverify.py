"""Integer-only, 144-bit verification of the Gaussian and chord upper envelopes."""
from pathlib import Path
import sys
w=Path(__file__).resolve().parent
if not (w/'audit.py').exists():sys.path.insert(0,str(w))
from audit import I,exp,log,sqrt,mx,mn
PANEL=72
mesh=[I(k)/PANEL for k in range(PANEL+1)]
def cert(N,a,b):
    h=1-a*a; av=1-a/2; x=N*h*av
    normalized=(1-b/2)*log(1+x)/x
    E=I('2.5'); result=3
    for it in range(9):
        # Store a rational upper bound for the extreme absolute radius, using the increasing scalar entropy ratio.
        x=I('0.10')
        while x-log(1+x)<=E:x=x+I('.05')
        R=1+x;K=x*x/(x-log(1+x)); H2=N+K*E
        B=sqrt(mx(0,H2/N-2*normalized))
        if B>=1:return False,float(B)
        J=(N-h*H2)/2+N*normalized
        V=[I(0),I(0)]
        for l,r in zip(mesh[:-1],mesh[1:]):
            for d in [1,2]:
                S=J-d*b*R;ch=N*(1-B)-d
                g=mx(-S*l+b*b*H2*l*l/2,-S*r+b*b*H2*r*r/2)
                up=exp(mn(g,mx(-ch*l,-ch*r)))
                V[d-1]=V[d-1]+(r**(d+1)-l**(d+1))*up/(d+1)
        P=(1-B**N-b*b*H2*V[0])*(1+I(1)/N)/b
        if P>1:return True,-1
        if P<=0:return False,float(P)
        c=(N+1)*b*b/2*V[1]*(K/P+2*N)+20*N*N*B**(N-1)
        if c<1:return True,float(c)
        new=-log(P)
        if new>=E:return False,float(c)
        E=new
    return False,float(c)
if __name__=='__main__':
    low,high=map(int,sys.argv[1:3]) if len(sys.argv)>2 else (100,150)
    worst=(-10,0,0)
    for N in range(low,high+1):
        for k in range(188,200):
            ok,v=cert(N,I(k)/200,I(k+1)/200)
            if not ok:raise ValueError((N,k,v))
            worst=max(worst,(v,N,k))
    print('all',12*(high-low+1),'boxes passed, maximal certified comparison',worst)
