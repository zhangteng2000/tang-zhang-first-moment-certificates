#ifndef TZ_TWOPEAK_HPP
#define TZ_TWOPEAK_HPP
#include "mpbounds.hpp"
#include <utility>
namespace twopeak {
using namespace iv;
inline R power(R x,int k){R z=1;for(;k;k/=2){if(k&1)z=z*x;if(k>1)x=sq(x);}return z;}
inline R floor_one(R u,R v,R c){
    if(u.h>=1)return 0;
    u=upper(u);
    R m=(ab(1-c*sq(u))+(c-1)*u)/(1-sq(u));
    return pos((1-u)*(1-v*m));
}
inline std::pair<R,R> fractions(R u,R v,R c,R bottom,int count){
    u=upper(u);v=upper(v);R z=0,w=0;
    R uu=sq(u),vv=sq(v);
    for(int i=0;i<count;i++){
        R t(-1.+2.*i/count,-1.+2.*(i+1)/count);
        R den=hi(sq(bottom),1+uu-vv*(1+sq(c)*uu)-2*u*(1-c*vv)*t);
        R rad=v*rt(pos(1-2*c*u*t+sq(c)*uu));
        z=hi(z,(rt(pos(1-2*u*t+uu))+rad)/den);
        w=hi(w,(rt(pos(sq(den-1+u*t)+uu*pos(1-sq(t))))+rad)/den);
    }
    return {upper(z),upper(w)};
}
inline R radial_product(int m,R mean,R square){
    R d=rt(pos((square-sq(mean))/(m-1)));
    R rest=mean-d;
    R cap=power(upper(mean),m);
    if(rest.l>0)cap=lo(cap,(mean+(m-1)*d)*power(rest,m-1));
    return upper(cap);
}
inline R rest_integral(int m,R a,R ell,R ss,R yy,R real,R q,R A,R B,int panels){
    R vx=pos(yy-sq(ss)),h=1-sq(a);
    R third=upper(lo(q,lo(ss+rt(pos((m-1)*vx)),m*ss-(m-1)*ell)));
    R deleted=upper(lo(2*third,lo(2*ss+rt(pos(2*(m-2)*vx)),m*ss-(m-2)*ell)));
    R del2=upper(lo(third*deleted,m*yy-(m-2)*sq(ell)));
    R deficit=pos(m*(ss+a*real-1)-((1+a)*deleted-2));
    R gap=pos(m*(h*yy+2*a*real-1)-(h*del2+2*a*deleted-2));
    R g=1-(m*ss-2*ell)/(m-2),prod=radial_product(m,ss,yy);
    R radstep=rt(pos(vx/(m-1))),small=ss-radstep,big=ss+(m-1)*radstep;
    R residual=0;
    for(int i=0;i<panels;i++){
        R tl=sq(R(i)/panels),th=sq(R(i+1)/panels),t(tl.l,th.h),w=a*t;
        R radial=power(pos(1-g*t),m-2);
        if(small.l>0)radial=lo(radial,(1+t*(big-1))*power(1+t*(small-1),m-1)/sq(1+t*(ell-1)));
        R damping=(t*(1-t)*deficit+sq(t)*gap/2)/sq(1+t*(third-1));
        damping=pos(damping);
        radial=radial/(1+damping+sq(damping)/2);
        // Sum of two removed contributions 2w Re(q)-w^2|q|^2
        // is at most twice the maximum of 2wr-w^2r^2 up to deleted/2.
        R plus=2*(1-sq(pos(1-w*deleted/2)));
        R ca=1+(-2*w*m*real+sq(w)*m*yy+plus)/(m-2);
        R geometric=power(rt(pos(ca)),m-2);
        R physical=prod*power(1+a*(1-t),m-2)/sq(ell);
        R DT=(sq(th)-sq(tl))/2;
        residual=residual+DT*(1+A*w+B*sq(w))*lo(lo(radial,geometric),physical);
    }
    return residual;
}
inline bool cell(int n,R a,R s,R y,R x,R p,R q,int angles,int panels){
    int m=n-2;R ell=1/(1+a),h=1-sq(a);
    R ss=(n*s-p-q)/m,yy=(n*y-sq(p)-sq(q))/m;
    if(ss.h<ell.l||yy.h<sq(ss).l)return true;
    ss=hi(ss,ell);yy=hi(yy,sq(ss));
    if(yy.l>((q+ell)*ss-q*ell).h)return true;
    R real=lower(pos(hi((n*x-p-q)/m,hi((1-ss)/a,(1-h*yy)/(2*a)))));
    if(real.l>ss.h)return true;
    if(real.l<=0)return false;
    R u=p/(n*real),v=q/(n*real),c=R(2*n)/(n+1);
    R floor=hi(floor_one(u,v,c),floor_one(v,u,c));
    if(floor.l<=0)return false;
    R zero=1/floor,one=(u+v+c*u*v)/floor;
    R prod=radial_product(m,ss,yy),pn=p*q*prod;
    R vr=pos(yy-sq(real)),end=lo(rt(pos(1-2*a*real+sq(a*ss))),ss);
    R endG=lo(prod,power(rt(pos(1-2*a*real+sq(a)*yy)),m));
    R g=1-(m*ss-2*ell)/(m-2);
    auto test=[&](R zero,R one,bool slow){
        R A=(n-1)*ss*one,B=R(n-1)/(n+1)*p*q*zero,L=(n-1)*ss*zero;
        R base=a*pn*L/(n+1)+(1+A*a+B*sq(a))*end*endG;
        if(base.l>=1)return false;
        if(g.l>0){
            R j=1/(sq(g)*m*(m-1)),j2=2*j/(g*(m+1)),j3=3*j2/(g*(m+2));
            if((base+m*vr*sq(a)*(j+A*a*j2+B*sq(a)*j3)).h<1)return true;
        }
        if(!slow||!panels)return false;
        R residual=rest_integral(m,a,ell,ss,yy,real,q,A,B,panels);
        return (base+m*vr*sq(a)*residual).h<1;
    };
    if(test(zero,one,false))return true;
    if(angles){
        auto z=fractions(u,v,c,floor,angles);zero=lo(zero,z.first);one=lo(one,z.second);
        z=fractions(v,u,c,floor,angles);zero=lo(zero,z.first);one=lo(one,z.second);
    }
    return test(zero,one,true);
}
inline bool sweep(int n,R a,R s,R y,R x,int np,int nq,int angles,int panels){
    if(n<5||a.l<=0)return false;
    R ell=1/(1+a),var=pos(y-sq(s));
    if((s-ell).l<=0)return false;
    R low=s+var/(s-ell),upp=lo(s+rt(pos((n-1)*var)),n*s-(n-1)*ell);
    if(low.l>upp.h)return true;
    auto cut=[](double l,double h,int i,int k){return i==0?l:(i==k?h:l+(h-l)*(double(i)/k));};
    for(int i=0;i<np;i++){
        R p(cut(low.l,upp.h,i,np),cut(low.l,upp.h,i+1,np));
        int m=n-1;R ss=(n*s-p)/m,yy=(n*y-sq(p))/m,var2=pos(yy-sq(ss));
        if(ss.h<ell.l||yy.h<sq(ss).l)continue;
        R l=ss;if((ss-ell).l>0)l=ss+var2/(ss-ell);
        l=hi(l,ell);
        R u=lo(p,lo(ss+rt(pos((m-1)*var2)),m*ss-(m-1)*ell));
        if(l.l>u.h)continue;
        for(int j=0;j<nq;j++){
            R q(cut(l.l,u.h,j,nq),cut(l.l,u.h,j+1,nq));
            if(!cell(n,a,s,y,x,p,q,angles,panels))return false;
        }
    }
    return true;
}
}
#endif
