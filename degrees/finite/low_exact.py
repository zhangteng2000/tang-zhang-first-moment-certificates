"""Exact coefficient and integral tests attached to the degree-eight and degree-nine arguments."""
import argparse
from fractions import Fraction
from bp import P, X, Y, R, bern

def integral(poly,l=0,h=1):
    return sum((P({(i,0):v*R(h**(j+1)-l**(j+1),j+1)}) for (i,j),v in poly.items()),P())

def degree8():
    # X=T=2 delta, Y is the integration variable. H is the endpoint polynomial.
    d=X/2; a=1-d; h=d*(2-d); U=R(3,4)-d/2
    v=R(25,96);w=R(3,4)
    for lower,upper,smax in [(R(0),v,R(5,24)),(v,w,R(99,280))]:
        B=1+6*smax; A=1-smax; Z=a+h*B
        K=integral(Y*(a+h*Y*A)**6); L=integral(Y*(1-Y)*(a+h*Y*A)**6)
        for t in (lower,upper):
            s2=t/6; s=R(0) if t==0 else (R(5,24) if t==v else R(99,280))
            C=a+h*Y;b=h*Y
            I=integral(sum(c*C**(7-k)*b**k*s2**(k//2)*(s if k%2 else 1)
                           for k,c in enumerate((1,0,-21,70,-105,84,-35,6))))
            H=(7*a*h*(1-7*d*(U-lower)/(8*B))*(Z*K+h*B*L)*d*(U-t)+(1-I)*Z**2).shift(-2,0)*4
            if t==w:H=H.shift(-1,0)*2
            # Every Bernstein coefficient positive on these dyadic subintervals implies H>0 on [0,1].
            bounds=[]
            for j in range(8):
                table=bern(H,R(j,8),R(j+1,8),R(0),R(1));bounds.append(min(map(min,table)))
            if min(bounds)<=0:raise ValueError((lower,t,min(bounds)))
            print('8 phase',lower,t,'Bernstein minimum',min(bounds))
    # Evaluate the primitive comparisons directly at the rational endpoints in the proof.
    def G(x):return (x**2+x**3)/2
    def val(p,l,h):return integral(p,R(l),R(h)).get((0,0),0)
    for u,l,h,mu,cap1,cap2 in [(R(0),R(0),R(1,2),R(3,8),'.702','2.490'),(R(1,2),R(0),R(1,4),R(0),'.957','1.441'),(R(1,2),R(1,4),R(1,2),R(1,4),'1.135','1.674')]:
        v=R(3,4)-u
        g=mu*(1-mu)*(v-mu/2)
        gp=v-(2*v+1)*mu+3*mu**2/2
        for de,cap in zip((l,h),(cap1,cap2)):
            aa=1-de;ab=g+gp*(de-mu)
            b1=(1-aa*Y/2)**2+R(14,5)*Y*ab
            b2=R(7,5)*((1-aa*Y)**2+aa**2*Y**2*u+2*Y*ab)
            total=7*(val(Y*G(b1),0,R(2,5))+val(Y*G(b2),R(2,5),1))
            if total>=R(cap):raise ValueError(('primitive',u,de,total,cap))
            print('8 primitive',u,de,'upper comparison',total)
    m=R(27,50);c=R(43,200)
    def H(a,e):
        return 7*val(Y*G((1-Y/2)**2+R(14,5)*Y*e),0,m)+7*c*val(Y*G(1+R(14,5)*Y*(1+3*Y)*e),m,a)
    if H(1,0)>=R('.944'):raise ValueError('primitive endpoint')
    for l,h,e,ule,uri in [(R(0),R(1,10),R(1,50),R(323,25),R(431,50)),(R(1,10),R(23,50),R(1,32),R(909,100),R(34,25))]:
        for de,cap in zip((l,h),(ule,uri)):
            result=(H(1-de,e)-H(1-de,0))/e
            if result>=cap:raise ValueError(('secant',de,result,cap))
            print('8 secant',de,e,result)

def degree9():
    from cert9a import full, create
    from final9cert import cover9,pcs,pts
    g,rest=full(R(7,8),2); f=create(R(7,8))[2]
    for poly,box,cap in [(f,('0','3/5','3/8','19/50'),'2.88'),(g,('0','3/10','0','3/16'),'3.57'),(g,('0','3/10','3/16','3/8'),'.64'),(g,('3/10','3/5','0','3/8'),'4.10'),(rest,('0','3/5','3/8','19/50'),'23.13')]:
        val=min(map(min,bern(poly,*map(R,box))))
        if val<=R(cap):raise ValueError((box,val,cap))
        print('9 reflected',','.join(box),'lower comparison',val)
    for box,extra,nrows in [((R(0),R('3/10'),0,R('19/50')),True,28),((R('3/10'),R('3/5'),0,R('19/50')),False,1)]:
        leaves,broken=cover9(box,extra)
        if broken or len(leaves)!=nrows:raise ValueError((box,len(leaves),broken))
        area=0
        for (x,y,z,w),kind,j,estimate in leaves:
            if not (box[0]<=x<y<=box[1] and box[2]<=z<w<=box[3]):raise ValueError('outside root')
            area+=(y-x)*(w-z)
            if estimate==0:
                if x!=0 or kind!='pair':raise ValueError('unexpected non-strict face')
                for poly in ((pcs+pts) if extra else pts)[j]:
                    coefficients=bern(poly,x,y,z,w)
                    if any(c<0 for row in coefficients for c in row) or any(c<=0 for c in coefficients[-1]):raise ValueError('non-strict interior')
        # Bisection produces disjoint interiors. Equality of areas also checks that no filtered cell was needed.
        if area!=(box[1]-box[0])*(box[3]-box[2]):raise ValueError('omitted rectangle')
        print('9 final',*(str(x) for x in box),'closed rectangles',len(leaves))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('degree',choices=[8,9],type=int);a=p.parse_args()
    (degree8 if a.degree==8 else degree9)()
