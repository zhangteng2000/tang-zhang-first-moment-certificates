#pragma once
#include "mpbounds.hpp"
namespace tagearly {
using namespace iv;
inline R exponentialPower(R base,R n){
    if(base.h<=0)return R(0);
    return E(n*L(R(std::max(base.h,0x1p-1000))));
}
inline int radial(const double* p,int panels,double* result){
    R N(p[0],p[1]),a(p[2],p[3]),s(p[4],p[5]),y(p[6],p[7]),x(p[8],p[9]);
    if(N.l<=1||a.l<=0||a.h>1)return 0;
    // Exactly s<=1 is a mathematical premise of the call. A target less
    // than 1 is rounded outward; a target equal to 1 is the exact singleton.
    if(s.h>1)return 0;
    R n=N+1,ell=1/(1+a),de=1-s,H=1-sq(a),variance=pos(y-sq(s));
    R rho=rt(pos((N-1)*variance)),d=rt(pos(variance/(N-1)));
    if((s-d).h<ell.l)return 1;
    auto gupper=[&](R t){
        return upper((1+t*(s-1+rho))*exponentialPower(1+t*(s-1-d),N-1));
    };
    auto glower=[&](R t){
        R z=1+t*(ell-1),last=1+t*(N*(s-ell)+ell-1);
        return lower(pos(last*E((N-1)*L(z))));
    };
    R P=gupper(1),mass=upper(lo(s,rt(pos((sq(s)-1+2*a*x)/sq(a))))),m0=lower(ab(x));
    if(mass.h<m0.l)return 1;
    R coef=lo(s,rt(pos(1-2*a*x+sq(a)*sq(mass))))+a*mass-sq(a)*s;
    R trace=pos(sq(s)-sq(m0)),B=rho+(N-1)*de-2*L1(a);
    if(B.l>0){
        R w=1/sq(B)+2*rho/(B*sq(B));
        R excess=pos(coef)*P+sq(a)*N*trace*w-H;
        *result=excess.h;if(excess.h<0)return 1;
    }
    int k=std::max(8,panels);
    std::vector<R> edge(k+1),g(k+1),glo(k+1),W(k+1),J(k+1),tail(k+1);
    for(int i=0;i<=k;i++){
        double r=double(i)/k;edge[i]=R(r*r);g[i]=gupper(edge[i]);glo[i]=glower(edge[i]);
    }
    for(int i=0;i<k;i++){
        R t=edge[i],u=edge[i+1],f=1+u*(ell-1);
        W[i+1]=W[i]+(sq(u)-sq(t))*g[i]/(2*sq(f));
        J[i+1]=J[i]+(u-t)*glo[i+1];
    }
    for(int i=k-1;i>=0;i--)tail[i]=tail[i+1]+(edge[i+1]-edge[i])*g[i];
    double worst=-INFINITY;
    for(int m=0;m<8;m++){
        double v=mass.h-m0.l;
        R absmean(m==0?m0.l:m0.l+v*(double(m)/8),
                  m==7?mass.h:m0.l+v*(double(m+1)/8));
        double best=INFINITY;
        for(int i=k/3;i<=k;i++){
            R t=edge[i],at=a*t,C=rt(pos(1-2*at*x+sq(at)*sq(absmean)));
            if(i==k)C=lo(C,s);
            R cc=C-sq(a)*(1-de*t),prod;
            if(i==k)prod=pos(cc+a*absmean)*P;
            else prod=(cc.h>=0?cc*g[i]:cc*glo[i])+a*absmean*P;
            R bound=prod+n*a*absmean*tail[i]+sq(a)*N*pos(sq(s)-sq(absmean))*W[i]-n*sq(a)*de*J[i]-H;
            best=std::min(best,bound.h);
            if(best<-.002)break;
        }
        worst=std::max(worst,best);
        if(best>=0){*result=worst;return 0;}
    }
    *result=worst;return 1;
}
}
