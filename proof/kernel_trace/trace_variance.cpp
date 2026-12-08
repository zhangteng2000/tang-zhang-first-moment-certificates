#include <algorithm>
#include <cmath>
#include "../kernel_fast/mpbounds.hpp"
using namespace iv;
// Positive binomial tail, normalized to constant coefficient one.
// Increasing the integer degree increases every nonnegative coefficient.
static double tail(int degree,int initial,double val){
    if(degree<=initial)return 1.;
    double result=1.;
    for(int j=degree-initial-1;j>=0;j--){
        double factor=up(up((degree-initial-j)*val)/(j+initial+1));
        result=up(1+up(factor*result));
    }
    return result;
}
extern "C" __declspec(dllexport) int tz_variance_trace(const double* p,int rounds,double* out){
    R N(p[0],p[1]),a(p[2],p[3]),s(p[4],p[5]),y(p[6],p[7]),x(p[8],p[9]);
    out[0]=y.l;out[1]=y.h;out[2]=x.l;out[3]=x.h;
    if(N.l<=4||N.h>200||a.l<=0||a.h>1||s.l<=0)return 0;
    try{
        R h=pos((1-a)*(1+a)),ell=1/(1+a),m=s-ell;
        if(m.l<=0)return 0;
        R de=(s.l==1&&s.h==1)?R(0):1-s;
        R base=(a+2)/(2*sq(1+a)),ymax=sq(s)+(N-1)*sq(m);
        int n=(int)std::ceil(N.h);
        for(int k=0;k<rounds;k++){
            R delta=ymax-y;
            if(delta.h<0)return 1;
            delta=pos(delta);R var=pos(y-sq(s)),b=delta/((N-1)*m);
            R d=rt(pos(var/(N-1))),low=pos(lo(delta/((N-1)*(m+d)),pos(m-d))),high=m+(N-1)*d;
            double factor=tail(n,2,(h*b).h);
            R K=upper(delta)/2,upperK=K*R(factor),z=h*low;
            R remainder=(N-1)*(N-2)*h*sq(low)/N*((N-3)*low*R(tail(n-1,3,z.h))/6
                                                      +high*R(tail(n-1,2,z.h))/2);
            upperK=lo(upperK,K+remainder);
            R cap=s+rt(pos((N-1)*var)),excessCap=lo(pos(cap-ell),N*m);
            R C=1-a*x/2,ref=1+N*h*C;
            if(ref.l<=0)break;
            R angular=R(.5)+ref/sq(1+h*excessCap);
            if(angular.l<=0)break;
            R rhs=h*(upperK-base)-de*(1+a/2);
            if(rhs.h<0)return 1;
            R allowed=upper(rhs)/(a*angular);
            x.l=std::max(x.l,(s-allowed).l);
            if(x.l>x.h)return 1;
            if(h.l>0){
                R threshold=base+(de*(1+a/2)+a*pos(s-x)*angular)/h;
                R needed=2*pos(threshold)/R(factor);
                y.h=std::min(y.h,(ymax-needed).h);
                if(y.l>y.h)return 1;
            }
        }
        out[0]=y.l;out[1]=y.h;out[2]=x.l;out[3]=x.h;return 0;
    }catch(...){return -1;}
}
