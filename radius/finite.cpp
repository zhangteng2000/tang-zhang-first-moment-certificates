#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "mpbounds.hpp"
using namespace iv;
static R integral(R k){
 if(k.l<=0) return R(.5);
 k=lower(k);
 return upper((1-(1+k)*E(-k))/sq(k));
}
static R finiteR(int M,R k){
 if(k.l<=0 || k.h>=M)return integral(k);
 k=lower(k);R ratio=k/M;
 return (R(M)*M)/(sq(k)*(M+1)*(M+2))*(1-(1+(M+1)*ratio)*E((M+1)*L1(-ratio)));
}
static bool certR(int N,R a,R Rcap,double& worst){
 const R n=N,h=1-sq(a),c=1/(1+a),ell=c;
 R s0=lower(L(hi(1,h*Rcap-a))), ar=upper(a);
 R opt=pos(L(2*ar/(1-ar))/2);
 auto ph=[&](R t){return (1-ar)*E(t)+2*ar*E(-t)-(1+ar);};
 R B=L1(n*(1-a)),B2=L1(n*h*(1-a/2)),d=hi(B,B2),w=R(0);
 // Here N > (1+a)/(1-a).  W=product |(1-a z)/(a-z)|.
 if(n.l<=((1+a)/(1-a)).h)return false;
 for(int j=0;j<5;j++){
  d=hi(d,s0);
  R tau=lower(d), z1=hi(s0,hi(opt,tau/n)), zl=hi(opt,(tau-z1)/(n-1));
  R spike=pos(ph(z1)+(n-1)*ph(zl))/(4*a);
  w=hi(w,L(spike+rt(1+sq(spike))));
  R gd=lower(d/n),s=E(gd);
  // Monotone on [gd,infinity) whenever the first derivative there is positive.
  if(((1-a)*sq(s)-2*a).l>0){
   R v=n*pos((1-a)*s+2*a/s-(1+a))/(4*a);
   w=hi(w,L(v+rt(1+sq(v))));
  }
  d=hi(d,B+w);
  // D >= W max(b,b2-a(W-1/W)); increasing in W here.
  R base=E(B),base2=E(B2),W=E(w);
  if((2*base-base2-2*a).l>0)
   d=hi(d,L(hi(base*W,base2*W-a*(sq(W)-1))));
 }
 d=lower(d);
 const R end=upper(E(n*L1(-c*(E(d/n)-1))));
 const R extra=lower(c*sq(pos(d-L(a+h*Rcap)))/(2*(n-1))); const R k0=lower(extra+c*d+ell-1), raw=upper(finiteR(N-1,k0)), rawExp=integral(k0);
 R hull(1e9);
 R xr=pos(Rcap-ell);
 R kR=lower(k0+xr-c*L1(h*xr));
 R spikeJ=upper(sq(Rcap)*upper(finiteR(N-1,kR)));
 if(k0.l>0){
 const R f0=sq(ell)*finiteR(N-1,k0);
 const R available=pos(n*(1-ell)-xr);
 R slope=0;
 for(double xl=0;xl<xr.h;){
  double delta=xl<1?.015625:xl<3?.03125:xl<8?.125:xl<16?.25:.5;
  double xh=std::min(xr.h,xl+delta);
  R x(xl,xh), k=lower(k0+R(xl)-c*L1(h*R(xl)));
  R cand=(2*ell+x)*raw;
  if(xl>0)cand=lo(cand,(sq(ell+x)*upper(finiteR(N-1,k))-f0)/x);
  slope=hi(slope,cand);xl=xh;
 }
 hull=lo(hull,(n-1)*f0+available*slope+spikeJ);
 }
 R entropyMin=lower(hf(pos(Rcap-1)));
 const R maxr=upper(Rcap), de=upper(pos(maxr-1)), width=maxr-ell;
 const R entropyMax=upper(n*(de*hf(ell-1)+(1-ell)*hf(de))/width);
 const R varScale=de.l>1e-6?upper(sq(de)/hf(de)):R(3);
 for(int j:{2,3,4,5,6,8,10,12,14,16}){
  R u=R(j)/8,H0=1+h*u,lam=1-c*h/H0;
  R b=lower(k0-c*L(H0)+c*h*u/H0);
  if(b.l<=0||lam.l<=0||((lam*ell)/b).h>=1)continue;
  R m=lam*ell/b, slope=sq(1+m)/(4*lam*b);
  R available=pos(n*(1-ell)-xr);
  R v=(n-1)*sq(ell/b)+available*slope+spikeJ;
  R dec(0);
  for(int py:{4,5,6,7,9,12,16,24}){
   R y=R(py)/8,k=b+lam*y,mass=pos((n-1)-available/y);
   dec=hi(dec,mass*sq(ell/k)*(1+k)*E(-k));
  }
  hull=lo(hull,upper(v-dec));
 }
 // Split the entropy at exact thresholds phi(j/4).  On each interval the
 // corresponding upper bound on all squared radial deviations is (j/4)^2.
 R loEnt(0);double mx=0;
 for(int m0: {1,2,3,4,5,6,7,8,9,10,12,14,16,18,20,22,24,28,32,40,48,96,256,1024}){
  R m=R(m0)/4,hiEnt=hf(m);
  if(hiEnt.h<entropyMin.l){loEnt=lower(hiEnt);continue;}
  if(loEnt.l>entropyMax.h)break;
  R d2=lo(hiEnt*varScale,lo(sq(m),n*(1-ell)*pos(Rcap-1)));
  R J=lo(hull,lo((n+d2)*raw,spikeJ+(n+d2-sq(Rcap))*raw));
  loEnt=hi(loEnt,entropyMin);
  R z1=hi(s0,d/n), zl=pos((d-z1)/(n-1));
  R A=lower((E(2*z1)+(n-1)*E(2*zl)-n*sq(a)-sq(h)*(n+d2))/(2*h));
  R T=upper(sq(a)*(n+d2)/2), ea=lo(end,upper(E(-A+T)));
  R base=k0;
  R ang=raw;
  const R radius=upper(Rcap);
  for(int idx:{1,2,3,4,5,6,7,8}){
   R t=R(idx)/8, k=lower(A-a*radius-T*t);
   if(k.l<=base.h || base.l<=0)continue;
   R kx=base*t;
   R partial=(1-(1+kx)*E(-kx))/sq(base);
   R improved=rawExp-partial+sq(t)*integral(k*t);
   ang=lo(ang,upper(improved));
  }
  J=lo(J,(n+d2)*ang);
  R score=upper(ea+a*E(-loEnt)*n/(n+1)+sq(a)*J);
  mx=std::max(mx,score.h);loEnt=lower(hiEnt);
 }
 R tail=upper(end+a*E(-hi(loEnt,entropyMin))*n/(n+1)+sq(a)*hull); if(entropyMax.h<loEnt.l)tail=R(0);
 mx=std::max(mx,tail.h);
 worst=std::max(worst,mx);return mx<1;
}
static bool certify(int N,R a,double& worst){
 R mx=1+(N-1)*(1-1/(1+a));
 double local=0;
 if(certR(N,a,R(1,mx.h),local)){worst=std::max(worst,local);return true;}
 bool ok=true;
 for(double l=1;l<mx.h;l+=l<3?.25:.5){
  local=0;double h=std::min(mx.h,l+(l<3?.25:.5));
  if(!certR(N,a,R(l,h),local)){ok=false;}
  worst=std::max(worst,local);
 }
 return ok;
}
int main(int argc,char**argv){
 if(argc!=5 && argc!=6)return 1;
 const int low=atoi(argv[1]),high=atoi(argv[2]),n0=atoi(argv[3]),n1=atoi(argv[4]);
 const int step=argc==6?atoi(argv[5]):1; if(step<=0)return 1;
 double global=0;int fail=0,limit=low,Nworst=0;long count=0;
 for(int i=low;i<high;i+=step){
  int upper=std::min(high,i+step);
  double box=0;int nb=0;
  for(int n=n0;n<=n1;n++){double v=0;bool ok=certify(n,R(double(i),double(upper))/10000,v);
   count++;if(!ok)nb++;if(v>box){box=v;Nworst=n;}}
  if(nb==0&&limit==i)limit=upper;
  if(nb&&fail==0)printf("First unexcluded strip %d/10000..%d/10000, worst N=%d upper=%.12g\n",i,upper,Nworst,box);
  fail+=nb;global=std::max(global,box);
 }
 printf("RESULT mark<=%d/10000 from %d/10000 N=%d..%d boxes=%ld failed=%d overallWorst=%.9g\n",limit,low,n0,n1,count,fail,global);
}
