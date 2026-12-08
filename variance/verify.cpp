#ifndef YUP
#define YUP 1050
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "fastiv.hpp"
using namespace iv;
struct Worker{
 int panels,maxdepth; long long closed=0,opened=0;
 R power(R v,int k){return k%2?rt(pos(v))*powi(pos(v),k/2):powi(pos(v),k/2);}
 bool test(R a,R m,int nl,int nh){
  R n(nl+1,nh+1),N(nl,nh),Y=R(YUP)/1000,h=1-sq(a),m2=sq(m),z=m2/Y;
  if(powi(1+a,nh).h<nl+1)return true;
  auto lowerB=[&](double b){
   R t=1-R(b)/4,M=N*h*t;if(t.l<0)return R(0);
   double Mx=std::max(0.,M.h);R L=Mx>0?L1(R(Mx))/Mx:R(1);
   R L0=2*t*L;R k=h*L0;
   return lower(1-h*Y+L0*(1+k/2+sq(k)/6+sq(k)*k/24));
  };
  double upperB=(2*a*m).h,loB=0,hiB=upperB;
  if(lowerB(upperB).l>upperB)return true;
  for(int i=0;i<15;i++){double mid=(loB+hiB)/2;if(lowerB(mid).l>mid)loB=mid;else hiB=mid;}
  R B=loB,v=pos(Y*sq(a)-B+z),qq=pos(1-B+sq(a)*m2);
  int qp=qq.h<1?nl+1:nh+1;
  R sums=0,sum=0,sum1=0,C=power(R(nh)/(nh-2),nh-2);
  for(int i=0;i<panels;i++){
    R t0=sq(R(i)/panels),t1=sq(R(i+1)/panels),r0=1-sq(R(panels-i)/panels),r1=1-sq(R(panels-i-1)/panels),dx=r1-r0;
    R V0=1-z*(2*t0-sq(t0)),V1=1-z+v*sq(r1);
    int nk=V1.h<1?nl:nh;
    sum=sum+(powi(t1,3)-powi(t0,3))/3*power(V0,nl-2);
    sum1=sum1+dx*power(V1,nk);
    R dl=1-B*t0+Y*sq(a*t0),dr=1-B*t1+Y*sq(a*t1),dd=hi(dl,dr);
    sums=sums+(sq(t1)-sq(t0))/2*power(dd,dd.h<=1?nl-2:nh-2);
  }
  R A=n*N/2*C*sq(m2)*(Y-m2)/powi(Y,3)*sum;
  R B1=2*n*m*rt(v/Y)*sum1;
  R da=1-B+sq(a)*Y;
  R sval=a*m+rt(qq)*power(da,da.h<=1?nl:nh)+N*(Y-m2)*power(R(nh)/(nh-1),nh-1)*sq(a)*sums;
  return sval.h<1 || (a*m+power(qq,qp)+A+B1).h<1;
 }
 bool run(R a,R m,int nl,int nh,int dep){
  if(test(a,m,nl,nh)){closed++;return true;}
  if(dep>=maxdepth){if(opened++<6)printf("OPEN N %d %d a %.8g %.8g m %.8g %.8g\n",nl,nh,a.l,a.h,m.l,m.h);return false;}
  if(nl<nh && (nh-nl)/(double)nl>1.0*std::max(a.h-a.l,m.h-m.l)){int mid=(nl+nh)/2;bool x=run(a,m,nl,mid,dep+1);return run(a,m,mid+1,nh,dep+1)&&x;}
  if((a.h-a.l)>=(m.h-m.l)){double mid=(a.l+a.h)/2;bool x=run(R(a.l,mid),m,nl,nh,dep+1);return run(R(mid,a.h),m,nl,nh,dep+1)&&x;}
  double mid=(m.l+m.h)/2;bool x=run(a,R(m.l,mid),nl,nh,dep+1);return run(a,R(mid,m.h),nl,nh,dep+1)&&x;
 }
};
int main(int ac,char**av){int lo=atoi(av[1]),hi=atoi(av[2]);Worker w{atoi(av[3]),atoi(av[4])};for(int k=0;k<8;k++){
 w.run(R(k/8.,(k+1)/8.),R(0,rt(R(10*YUP)/11000).h),lo,hi,0);
 printf("a %d/8 closed %lld open %lld\n",k+1,w.closed,w.opened);fflush(stdout);
 }return w.opened?2:0;}
