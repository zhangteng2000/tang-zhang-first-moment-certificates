#include <stdexcept>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using std::max; using std::min;
static double lo(double x){return x-(std::fabs(x)*2e-15+1e-80);}
static double hi(double x){return x+(std::fabs(x)*2e-15+1e-80);}
struct I {double l,h; I(double x=0):l(x),h(x){} I(double x,double y):l(x),h(y){}};
static I dec(double x){return I(lo(x),hi(x));}
static I operator+(I a,I b){return I(lo(a.l+b.l),hi(a.h+b.h));}
static I operator-(I a,I b){return I(lo(a.l-b.h),hi(a.h-b.l));}
static I operator*(I a,I b){double v[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return I(lo(*std::min_element(v,v+4)),hi(*std::max_element(v,v+4)));}
static I operator/(I a,I b){if(b.l<=0 && b.h>=0)throw std::runtime_error("invalid interval domain");return a*I(lo(1/b.h),hi(1/b.l));}
static I sq(I a){return I(a.l<=0 && a.h>=0?0:lo(min(a.l*a.l,a.h*a.h)),hi(max(a.l*a.l,a.h*a.h)));}
static I root(I a){return I(lo(std::sqrt(max(0.,a.l))),hi(std::sqrt(max(0.,a.h))));}
static I pos(I a){return I(max(0.,a.l),max(0.,a.h));}
static I meet(I a,I b){return I(max(a.l,b.l),min(a.h,b.h));}
static I minval(I a,I b){return I(min(a.l,b.l),min(a.h,b.h));}
static I maxval(I a,I b){return I(max(a.l,b.l),max(a.h,b.h));}
// Bounds for exp(-k/256) use (1-x/m)^m and (1+x/m)^(-m), m=2^20.
constexpr int Mexp=2048, last=72*Mexp;
static std::array<I,last+1> tab;
static void init_exp(){for(int i=0;i<=last;i++){I dx=I(i)/(Mexp*1048576.);I l=1-dx,h=1/(1+dx);for(int j=0;j<20;j++){l=sq(l);h=sq(h);}tab[i]=I(max(0.,l.l),min(1.,h.h));}}
static I negexp(I x){ // exp(-max(x,0)); monotonic, positive.
 double a=max(0.,x.l),b=max(0.,x.h);int k=a>=72?last:int(std::floor(a*Mexp));
 int m=b>=72?last:int(std::ceil(b*Mexp));return I(b>72?0:tab[m].l,tab[k].h);}
static I exp_cap(I exponent,I cap){ // upper only for min(exp(exponent),cap)
 double u=cap.h;
 if(exponent.h<=0)u=min(u,negexp(I(-exponent.h)).h);
 else if(exponent.h<8)u=min(u,(1/negexp(I(exponent.h))).h);
 return I(0,u);}

static I logpt(double x){
 if(!(x>0) || !std::isfinite(x))throw std::runtime_error("invalid interval domain");
 int k;double v=std::frexp(x,&k)*2;k--;double y=(v-1)/(v+1),y2=y*y,term=y,sum=y;
 for(int n=3;n<=23;n+=2){term*=y2;sum+=term/n;}
 double ans=2*sum+k*0.6931471805599453, err=4e-13*(1+std::fabs(ans)+std::abs(k));
 return I(ans-err,ans+err);
}
static I logint(I x){return I(logpt(x.l).l,logpt(x.h).h);}
static I ee(I x){ // exponential for arguments below 20; finite small tails admitted.
 if(x.h>20){std::fprintf(stderr,"exponential overflow %.8f %.8f",x.l,x.h);throw std::runtime_error("invalid interval domain");}
 if(x.h<=0)return negexp(-1*x);
 if(x.l>=0)return 1/negexp(x);
 return I(negexp(I(-x.l)).l,(1/negexp(I(x.h))).h);
}
static I mid(I x){return (x.l+x.h)*.5;}
static I cap1(I x){return meet(x,I(0,1));}
