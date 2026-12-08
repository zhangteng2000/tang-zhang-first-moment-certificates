#ifndef TZ_PEAK_PHASE
#define TZ_PEAK_PHASE
#include "twopeak.hpp"
namespace peakphase{
using namespace iv;
struct C{R re,im;};
inline C operator+(C a,C b){return {a.re+b.re,a.im+b.im};}
inline C operator-(C a,C b){return {a.re-b.re,a.im-b.im};}
inline C operator*(C a,C b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};}
inline C scale(C a,R x){return {a.re*x,a.im*x};}
inline R abs2(C a){return sq(a.re)+sq(a.im);}
inline R mag(C a){return rt(pos(abs2(a)));}
inline R meet(R a,R b){return {std::max(a.l,b.l),std::min(a.h,b.h)};}
inline C meet(C a,C b){return {meet(a.re,b.re),meet(a.im,b.im)};}
inline R clip(R v,R cap){return meet(v,R(-cap.h,cap.h));}
inline bool empty(R a){return a.l>a.h;}
inline R part(R x,int i,int k){
    auto cut=[&](int j){return j==0?x.l:(j==k?x.h:x.l+(x.h-x.l)*(double(j)/k));};
    return {cut(i),cut(i+1)};
}
inline bool exact_box(int N,R a,R s,R yy,R ss,R ell,R p,R q,C P,C Q,C nu,int panels){
    int m=N-2;R n=N+1;
    R vmag=meet(mag(nu),R(0,ss.h));if(empty(vmag))return true;
    if(vmag.l<=0)return false;
    R inv=1/sq(vmag);C invNu=scale({nu.re,-nu.im},inv);
    C u=scale(P*invNu,1/R(N)),v=scale(Q*invNu,1/R(N));
    R U=p/(N*vmag),V=q/(N*vmag);u={clip(u.re,U),clip(u.im,U)};v={clip(v.re,V),clip(v.im,V)};
    C uv=meet(u*v,scale((P*Q)*(invNu*invNu),1/sq(R(N))));
    C sum=meet(u+v,scale((P+Q)*invNu,1/R(N))),one{1,0};
    R c=2*R(N)/n;
    C defect=scale(uv,c)-sum,Phi=meet(one+defect,(one-u)*(one-v)+scale(uv,c-1));
    R pb=hi(mag(Phi),hi(twopeak::floor_one(U,V,c),twopeak::floor_one(V,U,c)));
    R second=pos(mag(one-u)*mag(one-v)-(c-1)*U*V);
    pb=hi(pb,second);
    if(pb.l<=0)return false;
    R zm=1/lower(pb),ef=lo(mag(defect)*zm,1+zm);
    R A=(N-1)*vmag*ef,B=(N-1)*p*q*zm/n,L=(N-1)*vmag*zm;
    R end=lo(mag(one-scale(nu,a)),ss);
    R prod=twopeak::radial_product(m,ss,yy);
    R endG=lo(prod,twopeak::power(rt(pos(1-2*a*nu.re+sq(a)*yy)),m));
    R base=a*p*q*prod*L/n+(1+A*a+B*sq(a))*end*endG;
    if(base.l>=1)return false;
    R vr=pos(yy-sq(vmag)),g=1-(m*ss-2*ell)/(m-2);
    if(g.l>0){
        R j=1/(sq(g)*m*(m-1)),j2=2*j/(g*(m+1)),j3=3*j2/(g*(m+2));
        if((base+m*vr*sq(a)*(j+A*a*j2+B*sq(a)*j3)).h<1)return true;
    }
    if(!panels)return false;
    R integ=twopeak::rest_integral(m,a,ell,ss,yy,nu.re,q,A,B,panels);
    return (base+m*vr*sq(a)*integ).h<1;
}
inline bool angles(int N,R a,R s,R y,R x,R p,R q,int angles,int panels){
    int m=N-2;R h=1-sq(a),ell=1/(1+a),ss=(N*s-p-q)/m,yy=(N*y-sq(p)-sq(q))/m;
    if(ss.h<ell.l||yy.h<sq(ss).l)return true;
    ss=hi(ss,ell);yy=hi(yy,sq(ss));if(yy.l>((q+ell)*ss-q*ell).h)return true;
    R real=meet(R(-ss.h,ss.h),R(hi((1-ss)/a,(1-h*yy)/(2*a)).l,ss.h));
    if(empty(real))return true;
    R sum=N*x-m*real;
    R en=N*(s-x),ImFull=lo(rt(pos(sq(s)-sq(x))),rt(pos(sq(s)-sq(1-a*x)))/a);
    auto realRange=[&](R rad,R other){
        R loB=hi(-rad,hi(rad-en,(1-h*sq(rad))/(2*a)));
        return meet(R(loB.l,rad.h),sum+R(-other.h,other.h));
    };
    R pr=realRange(p,q),qr=realRange(q,p);if(empty(pr)||empty(qr))return true;
    for(int i=0;i<angles;i++){
        R rp=part(pr,i,angles);
        R qr2=meet(qr,sum-rp);if(empty(qr2))continue;
        R ip=rt(pos(sq(p)-sq(rp)));C P{rp,ip};
        for(int j=0;j<angles;j++){
            R rq=part(qr2,j,angles);
            R re=meet(real,(N*x-rp-rq)/m);if(empty(re))continue;
            R lim=lo(rt(pos(sq(ss)-sq(re))),rt(pos(sq(ss)-sq(1-a*re)))/a);
            R iq=rt(pos(sq(q)-sq(rq)));
            for(int sign:{1,-1}){
                C Q{rq,sign*iq};
                R im=meet(R(-lim.h,lim.h),(N*R(-ImFull.h,ImFull.h)-ip-Q.im)/m);
                if(empty(im))continue;
                for(int k=0;k<angles;k++){
                    if(!exact_box(N,a,s,yy,ss,ell,p,q,P,Q,{re,part(im,k,angles)},panels))return false;
                }
            }
        }
    }
    return true;
}

inline bool sweep(int N,R a,R s,R y,R x,int np,int nq,int angles,int panels){
    if(N<5||a.l<=0)return false;
    R ell=1/(1+a),var=pos(y-sq(s));
    if((s-ell).l<=0)return false;
    R range(sq(s).l,sq(s).h);
    range=R((s+var/(s-ell)).l,lo(s+rt(pos((N-1)*var)),N*s-(N-1)*ell).h);
    if(empty(range))return true;
    for(int i=0;i<np;i++){
        R p=part(range,i,np);
        int m=N-1;R ss=(N*s-p)/m,yy=(N*y-sq(p))/m;
        if(ss.h<ell.l||yy.h<sq(ss).l)continue;
        R v=pos(yy-sq(ss)),low=ss;
        if((ss-ell).l>0)low=ss+v/(ss-ell);
        R qr(hi(ell,low).l,lo(p,lo(ss+rt(pos((m-1)*v)),m*ss-(m-1)*ell)).h);
        if(empty(qr))continue;
        for(int j=0;j<nq;j++){
            R q=part(qr,j,nq);
            if(twopeak::cell(N,a,s,y,x,p,q,24,panels))continue;
            if(angles<=0||!peakphase::angles(N,a,s,y,x,p,q,angles,panels))return false;
        }
    }
    return true;
}
}
#endif
