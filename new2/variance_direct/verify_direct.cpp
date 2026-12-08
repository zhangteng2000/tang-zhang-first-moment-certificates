// Only the real-segment variance estimate is used.
// Derived from the supplied variance/verify.cpp; the contour rule is absent.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "fastiv.hpp"
using namespace iv;

struct Worker {
 int panels,maxdepth;
 long long closed=0,opened=0;
 R power(R v,int k) {
  return k%2 ? rt(pos(v))*powi(pos(v),k/2) : powi(pos(v),k/2);
 }
 bool test(R a,R m,int nl,int nh) {
  R N(nl,nh),Y=R(21)/20,h=1-sq(a),m2=sq(m);
  if(powi(1+a,nh).h<nl+1)return true;
  auto lowerB=[&](double b) {
   R t=1-R(b)/4,M=N*h*t;
   if(t.l<0)return R(0);
   double Mx=std::max(0.,M.h);
   R L=Mx>0 ? L1(R(Mx))/Mx : R(1);
   R L0=2*t*L,k=h*L0;
   return lower(1-h*Y+L0*(1+k/2+sq(k)/6+sq(k)*k/24));
  };
  double upperB=(2*a*m).h,loB=0,hiB=upperB;
  if(lowerB(upperB).l>upperB)return true;
  for(int i=0;i<15;i++) {
   double mid=(loB+hiB)/2;
   if(lowerB(mid).l>mid)loB=mid;else hiB=mid;
  }
  R B=loB,qq=pos(1-B+sq(a)*m2),sums=0;
  for(int i=0;i<panels;i++) {
   R t0=sq(R(i)/panels),t1=sq(R(i+1)/panels);
   R dl=1-B*t0+Y*sq(a*t0),dr=1-B*t1+Y*sq(a*t1),dd=hi(dl,dr);
   sums=sums+(sq(t1)-sq(t0))/2*power(dd,dd.h<=1?nl-2:nh-2);
  }
  R da=1-B+sq(a)*Y;
  R value=a*m+rt(qq)*power(da,da.h<=1?nl:nh)
       +N*(Y-m2)*power(R(nh)/(nh-1),nh-1)*sq(a)*sums;
  return value.h<1;
 }
 bool run(R a,R m,int nl,int nh,int dep) {
  if(test(a,m,nl,nh)){closed++;return true;}
  if(dep>=maxdepth) {
   if(opened++<6)
    std::printf("OPEN N %d %d a %.8g %.8g m %.8g %.8g\n",nl,nh,a.l,a.h,m.l,m.h);
   return false;
  }
  if(nl<nh && (nh-nl)/(double)nl>std::max(a.h-a.l,m.h-m.l)) {
   int mid=(nl+nh)/2;
   bool x=run(a,m,nl,mid,dep+1);
   return run(a,m,mid+1,nh,dep+1)&&x;
  }
  if((a.h-a.l)>=(m.h-m.l)) {
   double mid=(a.l+a.h)/2;
   bool x=run(R(a.l,mid),m,nl,nh,dep+1);
   return run(R(mid,a.h),m,nl,nh,dep+1)&&x;
  }
  double mid=(m.l+m.h)/2;
  bool x=run(a,R(m.l,mid),nl,nh,dep+1);
  return run(a,R(mid,m.h),nl,nh,dep+1)&&x;
 }
};

int main(int argc,char**argv) {
 if(argc!=5){std::fprintf(stderr,"usage: verify_direct Nlo Nhi panels depth\n");return 2;}
 int lo=std::atoi(argv[1]),hi=std::atoi(argv[2]);
 Worker w{std::atoi(argv[3]),std::atoi(argv[4])};
 if(lo<19||hi<lo||hi>99||w.panels<1||w.maxdepth<0)return 2;
 for(int k=0;k<8;k++) {
  w.run(R(k/8.,(k+1)/8.),R(0,rt(R(21)/22).h),lo,hi,0);
  std::printf("a %d/8 closed %lld open %lld\n",k+1,w.closed,w.opened);
  std::fflush(stdout);
 }
 return w.opened?2:0;
}
