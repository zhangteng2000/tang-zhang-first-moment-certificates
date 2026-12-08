#include <limits>
#include <cmath>
#include <algorithm>
#include "momentdual/mpbounds.hpp"
#include <immintrin.h>
#include <cmath>
#include <vector>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <array>
#include <map>
#include <memory>
using std::vector;using std::max;using std::min;using std::pair;
const int Q=44,KMAX=44;
const double EPS=2e-15,TINY=1e-28;
double down(double x){if(!std::isfinite(x))std::abort();return x-fabs(x)*EPS-TINY;}double up(double x){if(!std::isfinite(x))std::abort();return x+fabs(x)*EPS+TINY;}
struct I {double l,h; I(double x=0):l(x),h(x){} I(double x,double y):l(x),h(y){}};
#define RDOWN (_MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC)
#define RUP (_MM_FROUND_TO_POS_INF | _MM_FROUND_NO_EXC)
#define DNB(op,x,y) _mm_cvtsd_f64(_mm_##op##_round_sd(_mm_set_sd(x),_mm_set_sd(y),RDOWN))
#define UPB(op,x,y) _mm_cvtsd_f64(_mm_##op##_round_sd(_mm_set_sd(x),_mm_set_sd(y),RUP))
I enclosed(double lo,double hi){if(!std::isfinite(lo)||!std::isfinite(hi))std::abort();return I(lo,hi);}
I operator+(I x,I y){return enclosed(DNB(add,x.l,y.l),UPB(add,x.h,y.h));}
I operator-(I x,I y){return enclosed(DNB(sub,x.l,y.h),UPB(sub,x.h,y.l));}
I operator*(I x,I y){
 if(x.l>=0){if(y.l>=0)return enclosed(DNB(mul,x.l,y.l),UPB(mul,x.h,y.h));if(y.h<=0)return enclosed(DNB(mul,x.h,y.l),UPB(mul,x.l,y.h));return enclosed(DNB(mul,x.h,y.l),UPB(mul,x.h,y.h));}
 if(x.h<=0){if(y.l>=0)return enclosed(DNB(mul,x.l,y.h),UPB(mul,x.h,y.l));if(y.h<=0)return enclosed(DNB(mul,x.h,y.h),UPB(mul,x.l,y.l));return enclosed(DNB(mul,x.l,y.h),UPB(mul,x.l,y.l));}
 if(y.l>=0)return enclosed(DNB(mul,x.l,y.h),UPB(mul,x.h,y.h));if(y.h<=0)return enclosed(DNB(mul,x.h,y.l),UPB(mul,x.l,y.l));
 return enclosed(std::min(DNB(mul,x.l,y.h),DNB(mul,x.h,y.l)),std::max(UPB(mul,x.l,y.l),UPB(mul,x.h,y.h)));
}
I operator/(I x,I y){if(y.l<=0&&y.h>=0){fprintf(stderr,"ZERO DIVISOR\n");abort();}return x*enclosed(DNB(div,1.,y.h),UPB(div,1.,y.l));}
I sq(I x){if(x.l>=0)return enclosed(DNB(mul,x.l,x.l),UPB(mul,x.h,x.h));if(x.h<=0)return enclosed(DNB(mul,x.h,x.h),UPB(mul,x.l,x.l));double y=std::max(-x.l,x.h);return enclosed(0,UPB(mul,y,y));}
I powi(I x,int n){if(n==0)return I(1);if(n==1)return x;if(n==2)return sq(x);I z=sq(powi(x,n/2));return n%2?x*z:z;}
I sqr(I x){double l=std::max(0.,x.l),h=std::max(0.,x.h);return enclosed(DNB(sqrt,l,l),UPB(sqrt,h,h));}
I nonneg(I x){return I(max(0.,x.l),max(0.,x.h));}
I range(I x,int t){return I(x.l-0./(t+1),x.h);}
double U(double x){return x+fabs(x)*1e-12+1e-18;}double low(double x){return x-fabs(x)*1e-12-1e-18;}
double po(double x,int i){double a=1;for(int j=0;j<i;j++)a*=x;return a;}
double halfpo(double x,int k){return k%2?sqrt(max(0.,x))*po(x,k/2):po(x,k/2);}
const int NN=Q+2;
int N=9,n=10,numT=32,numD=5; long long cells=0,pass=0,fails=0;
double comb[NN][NN],cj[NN];int initial=0;
struct Prof {I v,H,H1,Ka,Ke,P,J;int kr,kl;I mid;};
struct region {I a,r,u;};
// upper hull over a box in means; each uncertain profile interval may contribute at either variance endpoint
struct HullPair{int i,j; double frac;};
struct Env {
 vector<Prof> prof; I u;
 std::vector<int> inside;
 std::vector<HullPair> pairs;
 void prepare(){
  int count=prof.size(); inside.clear(); pairs.clear();
  for(int i=0;i<count;i++){
   I v=prof[i].v;
   if(v.h>=u.l&&v.l<=u.h){inside.push_back(i);continue;}
   for(int j=0;j<count;j++){
    double frac;
    if(v.h<u.l){
     if(prof[j].v.h<u.l)continue;
     frac=min(1.,((I(prof[j].v.h)-u.l)/(I(prof[j].v.h)-v.h)).h);
    }else{
     if(prof[j].v.l>u.h)continue;
     frac=min(1.,((I(u.h)-prof[j].v.l)/(I(v.l)-prof[j].v.l)).h);
    }
    pairs.push_back({i,j,frac});
   }
  }
 }
 double upper(const vector<double>& H)const{
  double best=-1e70;
  for(int i:inside)best=max(best,H[i]);
  for(const auto& p:pairs){
   if(H[p.i]<H[p.j])continue;
   best=max(best,(I(H[p.j])+I(p.frac)*(I(H[p.i])-H[p.j])).h);
  }
  return best;
 }
};
void elemadd(std::array<I,NN>& e,I z,int k){for(int j=k;j>0;j--)e[j]=e[j]+z*e[j-1];}
template<class T> vector<double> exv(const Env& E,T fn){vector<double> v;for(auto p:E.prof)v.push_back(fn(p));return v;}
I kx(I a,I h,I l,I R,double tl,double th){return I(a.l,a.h)*I(tl,th);}
struct Info {I a,R,u,l,h,dl;Env E;double eratio,P,jp;bool valid=true;mutable std::map<std::pair<int,int>,std::vector<double>> psCache;};
Info prep(region b){
 I a=b.a,R=b.r,u=b.u,dl=I(1)-a,h=dl*(I(1)+a),l=I(1)/(I(1)+a);
 Info g={a,R,u,l,h,dl,{{},u},0,0,0,true}; Env& E=g.E;
 if(R.l>up((N*a/(I(1)+a)).h)||u.h<((powi(R-1,2))/(N-1)).l||u.l>((R-1)*(I(1)-l)).h){g.valid=false;return g;}
 static std::map<std::array<double,4>,std::vector<Prof>> table;
 std::array<double,4> key{a.l,a.h,R.l,R.h};
 auto found=table.find(key);
 if(found!=table.end()){
   E.prof=found->second;
 }else{ I wt[NN],es[NN],wr[NN],H0=0,ar[NN],dr[NN];for(int k=0;k<=N;k++){ar[k]=powi(a,k);dr[k]=powi(dl,k);}
 for(int m=0;m<N;m++) H0=H0-I(N-m)*ar[m]/n;
 for(int j=0;j<=N;j++){I s=0;for(int k=j;k<=N;k++)s=s+I(comb[k][j])*ar[N-k];wt[j]=s*dr[max(0,j-2)]/I(n*comb[N][j]);}
 // H normalized from nonnegative y. K uses radial expansion in t; Jensen on denominator.
 for(int kr=1;kr<=N;kr++)for(int kl=0;kl<=N-kr;kl++){
  int km=N-kr-kl;if(!km)continue;
  I m=(I(N)-I(kr)*R-I(kl)*l)/km;m.l=max(m.l,l.l);m.h=min(m.h,R.h);if(m.l>m.h)continue;
  I vr=(I(kr)*sq(R-1)+I(kl)*sq(l-1)+I(km)*sq(m-1))/N;
  I yr=(I(1)+a)*R-1,ym=nonneg((I(1)+a)*m-1);
  std::array<I,NN> ey={},ee={},ep={};ey[0]=ee[0]=ep[0]=1; int z=0;
  for(int pl=0;pl<N;pl++){I rr=pl<kr?R:pl<kr+kl?l:m, y=pl<kr?yr:pl<kr+kl?I(0):ym;
   ++z;elemadd(ey,y,z);elemadd(ee,rr,z);elemadd(ep,I(1)-a*rr,z);}
  I H=H0, H1=-N,I1=0,I2=0,P=ee[N],J=0;
  for(int j=0;j<=N;j++){
   I w=ar[N-j]*powi(h,j)*ee[j];I1=I1+w/(j+2);I2=I2+w/(j+3);J=J+ep[j]/comb[N][j];
   if(j>=2){H=H+wt[j]*ey[j];H1=H1+dr[j-2]*ey[j];}}
  I wtmean=(I2/I1); wtmean.h=min(wtmean.h,up((N+2.)/(N+3.))); // valid by positivity of t coefficients
  I ka=I(N)*a*(I(1)+a)*I1/sq(a+h*R*wtmean);
  I fe=(I(1)+dl*I(N)*a+sq(dl)*(H1+I(N)));I ke=fe*I(N)*a*(I(1)+a)/sq(a+h*R);
  E.prof.push_back({vr,H,H1,ka,ke,P,J-P,kr,kl,m});
 }
 if(table.size()>=4096)table.clear();
 table.emplace(key,E.prof);
 }
 E.prepare();
 if(E.prof.size()==0){g.valid=false;return g;}
 if(E.upper(exv(E,[](auto p){return p.H.h;}))<0||E.upper(exv(E,[](auto p){return p.H1.h;}))<0){g.valid=false;return g;}
 g.P=min(1.,E.upper(exv(E,[](auto p){return p.P.h;})));
 // The center of the least enclosing disk remains a convex combination of
 // unmarked contact points after the normalization E|q|=1.  Each weight is at
 // most 1/2. The two AM--GM budgets have masses 2 and N-2.
 I distanceBudget=powi(I(1)+a,N-2)*(I(1)+sq(a));
 if((distanceBudget*g.P).h<n){g.valid=false;return g;}

 g.jp=low(-E.upper(exv(E,[](auto p){return -p.J.l;})));
 I hmax=I(N)*a*h; double Bmax=min((I(N)/(I(4)*R)).h,(hmax/sq(a)).h);
 double Bend=(hmax/sq(a+h*R)).h;
 // e≤1 (from compression gauge), and H≤... combined bound for eratio
 double el=0,eh=40;
 auto f=[&](double e){double wx=(I(e)*dl.h*Bmax).h,we=(I(e)*dl.h*Bend).h;
   auto rel=[](double v){I t(v),z=I(1)+t/2+sq(t)/6+powi(t,3)/24;return (z/(I(1)+t*z)).l;};
   double c=(I(e)*rel(wx)).l,ce=(I(e)*rel(we)).l;
   auto HS=exv(E,[&](auto p){return (p.H-I(c)*p.Ka).h;});if(E.upper(HS)<0)return true;
   auto HE=exv(E,[&](auto p){return (p.H1-I(N)*a/2-I(N)*a*(I(1)+a)*e/2-I(ce)*p.Ke).h;});return E.upper(HE)<0;};
 // monotonicity holds in actual fixed B but e*rel(eBmax) increases; strict upper excludes larger e by original reflected product monotonicity. If upper end fails, use eratio 1/dl.l or generic.
 if(!f(eh)){g.eratio=dl.l>0?up(1/dl.l):1e200;return g;}
 for(int j=0;j<13;j++){double m=(eh+el)/2;if(f(m))eh=m;else el=m;}
 g.eratio=eh;return g;
}

std::array<double,NN> order_bounds(const Info& g){
 I R=g.R,l=g.l,u=g.u;
 I m=(I(N)-R)/(N-1),v=nonneg(I(N)*(u-sq(R-1)/(N-1))/(N-1));
 std::array<double,NN> result{};result[0]=R.h;
 for(int k=1;k<N;k++) result[k]=min(result[k-1],min((m+sqr(I(N-1-k)*v/k)).h,(l+(I(N)-R-I(N-1)*l)/k).h));
 return result;
}
// True loss variables span a simplex. Replace the ordered reflection coefficients
// by lower bounds and use the exact concave product maximizer on that simplex.
double angular_max(const std::array<double,NN>& coef,double sumloss){
 if(sumloss<=0||coef[0]<1e-18)return 1.;
 I csum=0,capacity[NN];double lam=0;
 for(int j=0;j<N;j++){capacity[j]=I(1)/coef[j];csum=csum+capacity[j];lam=max(lam,((csum-sumloss)/(j+1)).h);}
 I prod=1;for(int j=0;j<N;j++){double f=min(1.,(I(lam)*coef[j]).h);prod=prod*max(0.,f);}return min(1.,sqr(prod).h);
}
void enhance(Info& g){
 constexpr int T=24;const Env& E=g.E;I a=g.a,h=g.h,del=g.dl;
 if(del.l<.001)return;
 auto ord=order_bounds(g);
 std::array<std::array<double,NN>,T+1> coeff{};
 for(int j=0;j<=T;j++){I t0=I(j)/T,t1=I(std::min(T,j+1))/T;double prev=0.;
  for(int k=0;k<N;k++){auto co=[&](I t){return (I(2)*a*h*t/sq(a+h*ord[k]*t)).l;};prev=max(prev,min(co(t0),co(t1)));coeff[j][k]=prev;}}
 std::vector<std::array<I,T+1>> mass(E.prof.size());
 for(int i=0;i<(int)E.prof.size();i++){const auto& p=E.prof[i];int km=N-p.kr-p.kl;
  auto phi=[&](I t){return powi(a+h*t*g.R,p.kr)*powi(a+h*t*g.l,p.kl)*powi(a+h*t*p.mid,km);};
  I prev=phi(0);for(int j=0;j<T;j++){I right=phi(I(j+1)/T),mid=phi(I(2*j+1)/(2*T));mass[i][j]=I((mid/T).l,((prev+right)/(2*T)).h);prev=right;}mass[i][T]=prev;}
 auto test=[&](double ratio){double budget=max(0.,(I(N)*ratio*del).l);
  double M[T+1]{};for(int j=0;j<=T;j++)M[j]=angular_max(coeff[j],budget);
  std::vector<double> raw(E.prof.size()),scaled(E.prof.size());
  for(int i=0;i<(int)E.prof.size();i++){
   I s=0,loss=0;for(int j=0;j<T;j++){s=s+mass[i][j]*M[j];loss=loss+mass[i][j]*(I(1)-M[j]);}raw[i]=s.h;scaled[i]=(E.prof[i].H-loss/sq(del)).h;}
  if(E.upper(raw)<1||E.upper(scaled)<0)return true;
  I lower=I(1)+I(N)*del+I(N)*a*sq(del)/2+I(N)*a*h*I(ratio)*del/2;
  for(int i=0;i<(int)E.prof.size();i++){
   raw[i]=(mass[i][T]*M[T]).h;scaled[i]=(E.prof[i].H1-I(N)*a/2-I(N)*a*(I(1)+a)*ratio/2-mass[i][T]*(I(1)-M[T])/sq(del)).h;}
  return E.upper(raw)<lower.l||E.upper(scaled)<0;
 };
 double lo=0.,hi=min(g.eratio,up(1/del.l));for(int j=0;j<10;j++){double m=(lo+hi)/2;if(test(m))hi=m;else lo=m;}g.eratio=hi;
}
// Verified k-th roots. The initial floating guess only affects running time;
 // interval exponentiation certifies both endpoints.
I rtk(I xx,int k){xx=nonneg(xx);if(k==1)return xx;double l=xx.l<=0?0:pow(xx.l,1./k),h=xx.h<=0?0:pow(xx.h,1./k);
 for(int i=0;l>0&&powi(I(l),k).h>xx.l;i++)l=i>8?l*.99:low(l);
 for(int i=0;powi(I(h),k).l<xx.h;i++)h=i>8?h*1.01+1e-12:U(h);
 return I(l,h);}
struct Quad{double t0,t1,m1,m2,psmin,cc[NN],ra[NN],sig0,sig1,mass;};
struct calc{const Info& g; I gma,Om;vector<Quad> qu;double eu,elo,El,P,Jp,eps,Lhi,LaHi,Pgamma;std::array<double,NN> cphase{},caref{};I A,l,uu,rr,mb,Cb,Db,cf,cs;
 calc(const Info& gg,int T,int shift=100,double edown=0.,double eup=1.):g(gg){gma=I(shift)/100;A=g.a*gma;l=g.l;uu=g.u;rr=g.R;
 I y=I(1)+uu/(I(1)-l),bu=I(1)+uu/(l*y),xx=g.a*(I(1)-gma),hh=I(1)+sq(xx)-I(2)*xx*(g.a-I(n)*bu/N);
 Om=(shift==100?I(1): N%2?sqr(nonneg(hh))*powi(nonneg(hh),N/2):powi(nonneg(hh),N/2));
 auto contact_product=[&](I b,I b0,double angular){
  I re_s=b0-I(angular)/sq(rr);
  I zz=I(N)*g.a-I(n)*re_s;
  zz.l=max(zz.l,-double(N-2));
  I residual=nonneg(I(1)+sq(b)-I(2)*b*I(zz.l)/(N-2));
  I remaining=powi(residual,(N-2)/2);
  if(N%2)remaining=remaining*sqr(residual);
  return (I(1)+sq(b))*remaining;
 };
 Om.h=min(Om.h,contact_product(xx,bu,max(edown,0.)).h);

 eu=g.eratio>=1e150?1.:min(1.,(I(g.eratio)*g.dl).h);eu=min(eu,eup);elo=edown;P=g.P;Jp=g.jp;El=g.eratio;
 mb=g.a*(I(1)-gma);
 Pgamma=max(0.,-g.E.upper(exv(g.E,[&](auto p){return -(powi(I(1)-gma+gma*rr,p.kr)*powi(I(1)-gma+gma*l,p.kl)*powi(I(1)-gma+gma*p.mid,N-p.kr-p.kl)).l;})));

 if(shift<100){ I c=I(1)-g.a*mb;Db=mb*c/A;Cb=I(n)-I(N)*g.a*mb-Db;
  Lhi=g.E.upper(exv(g.E,[&](auto p){return (powi(mb+c*rr,p.kr)*powi(mb+c*l,p.kl)*powi(mb+c*p.mid,N-p.kr-p.kl)).h;}));
  I m=(I(N)-rr)/(N-1),v=nonneg(I(N)*(uu-sq(rr-1)/(N-1))/(N-1));I r2=I(min(rr.h,min((m+sqr(I(N-2)*v)).h,(I(N)-rr-I(N-2)*l).h)));
  cf=I(2)*mb*c/sq(mb+c*rr);cs=I(2)*mb*c/sq(mb+c*r2);
  auto ord=order_bounds(g);double prev=0.,pr2=0.;for(int j=0;j<N;j++){prev=max(prev,(I(2)*mb*c/sq(mb+c*ord[j])).l);cphase[j]=prev;pr2=max(pr2,(I(2)*g.a*g.h/sq(g.a+g.h*ord[j])).l);caref[j]=pr2;}
  LaHi=g.E.upper(exv(g.E,[&](const Prof& p){return (powi(g.a+g.h*rr,p.kr)*powi(g.a+g.h*l,p.kl)*powi(g.a+g.h*p.mid,N-p.kr-p.kl)).h;}));

 }

 auto& cachePS=g.psCache[{T,shift}];bool fillPS=cachePS.empty();if(fillPS)cachePS.resize(T+1);
 for(int j=0;j<=T;j++){double t0=j/(double)T,t1=min(1.,(j+1)/(double)T); I tt(t0,t1),X=A*tt;
  // B, Y and cap at interval [t0,t1]. Critical value for centered integral similarly endpoint.
  I b=I(1)-X*l,tm=I(N)*X*(I(1)-l);double sig=(sq(I(1)-X)+sq(X)*uu).h;
  Quad z={};z.t0=t0;z.t1=t1;z.m1=((sq(I(t1))-sq(I(t0)))/2).h;z.m2=((powi(I(t1),3)-powi(I(t0),3))/3).h;
  z.sig0=sig;z.sig1=X.h;z.mass=t1-t0;
  for(int k=N-2;k<=N;k++){double cap=powi(b,k).h;for(int p=1;p<=k;p++){double H=max(0.,min((X*rr-1).h,(tm/p-b).h));
    cap=max(cap,(powi(b,k-p)*powi(I(H),p)).h);} z.ra[k]=cap;
   // excludable minimum |1-x q| by |1-xR|_+
   double del=(I(N-k)*sq(nonneg(I(1)-X*rr))).l;
   auto de=[&](double e){I w=(I(N)*(I(sig)+I(2)*X*e)-del)/k;
      auto hp=[&](I x){x=nonneg(x);return k%2 ? sqr(x)*powi(x,k/2):powi(x,k/2);};
      I z=I(1)+I(2*N)*X*e/(I(k)*sq(b));
      return max(0.,min((I(cap)*hp(z)).h,hp(w).h));};
   z.cc[k]=de(eu);
   if(k==N-2)z.ra[k]=U((de(0)+de(eu)+4*de(eu/2))/6.); // replaced below: Simpson cannot bound min; use trapezoidal chord on each constrained envelope
   if(k==N-2){
     // integrate 2(1-s) g(s), use right endpoints at eighths (monotone)
     I ss=0;for(int k1=1;k1<=8;k1++){I w=I(17-2*k1)/64;ss=ss+w*de((I(eu)*k1/8).h);}
     z.ra[k]=ss.h;}
   if(k==N-1)z.ra[k]=de(0);
  }

  if(fillPS){I ss=gma*I(t0);
  I lps=I(-N)*sq(ss)*uu/(I(2)*sq(I(1)+ss*(l-1)));
  if(l.h<1 && (uu+sq(I(1)-l)).l>0){
   I y=I(1)+uu/(I(1)-l),p=uu/(uu+sq(I(1)-l));
   I lg1=I(1)+ss*(l-1),lg2=I(1)+ss*(y-1);
   if(lg1.l>0&&lg2.l>0){auto lg=[](I xx){return I(iv::one(xx.l,3,2),iv::one(xx.h,2,2));};
    I v=I(N)*(lg(lg2)+p*(lg(lg1)-lg(lg2)));lps.l=max(lps.l,v.l);}
  }
  cachePS[j]=max(0.,iv::one(lps.l,3,0));}z.psmin=cachePS[j];
  qu.push_back(z);
 }
 }
 void conc(){
 if(g.h.l<=.0001)return;
 int k=N-2,nb=8;
 I h=g.h,a=g.a,R=g.R,l=g.l,u=g.u;
 I m=(I(N)-R)/(N-1),v=nonneg(I(N)*(u-sq(R-1)/(N-1))/(N-1));
 double r2=min(R.h,min((m+sqr(I(N-2)*v)).h,(I(N)-R-I(N-2)*l).h));
 I lower=I(1)+I(N)*g.dl+I(N)*a*sq(g.dl)/2+I(N)*a*h*elo/2;I E2=rtk(sq(lower),k);I E0=rtk(sq(lower),N);
 struct Ax{I y;I f;};Ax d1[8],d2[8];
 for(int i=0;i<nb;i++){I r=(I(nb-i)*l.l+I(i)*R.h)/nb;I rp=(I(nb-i-1)*l.l+I(i+1)*R.h)/nb;
  I s=(I(nb-i)*l.l+I(i)*r2)/nb;I sp=(I(nb-i-1)*l.l+I(i+1)*r2)/nb;
  d1[i]={I(r.l,rp.h),I(1)/rtk(sq(a+h*I(r.l,rp.h)),k)};
  d2[i]={I(s.l,sp.h),I(1)/rtk(sq(a+h*I(s.l,sp.h)),k)};}
 for(auto& z:qu){
  I x=A*I(z.t0,z.t1);I c=x*h/a;
  vector<double> vals;
  for(const auto& pr:g.E.prof){
   int mm=N-pr.kr-pr.kl;I en=powi(I(1)+c*sq(R),pr.kr)*powi(I(1)+c*sq(l),pr.kl)*powi(I(1)+c*sq(pr.mid),mm);
   vals.push_back(sqr(en).h);}
  I G(1.,max(1.,g.E.upper(vals)));I G2=rtk(sq(G),k),G0=rtk(sq(G),N);
  I base0=G0+x/(a*h)*(sq(a)*G0-E0);
  auto hp=[&](I y,int j){y=nonneg(y);return j%2 ? sqr(y)*powi(y,j/2):powi(y,j/2);};
  z.cc[N]=min(z.cc[N],hp(base0,N).h);
  I pr1[8],pr2[8];for(int i=0;i<nb;i++){pr1[i]=I(1)/rtk(I(1)+c*sq(d1[i].y),k);pr2[i]=I(1)/rtk(I(1)+c*sq(d2[i].y),k);}
  double upper=0;
  I sig=sq(I(1)-x)+sq(x)*u+I(2)*x*eu;
  I peak=sq(I(1)-x*R);I upperpeak=peak+I(2*N)*x*eu;
  auto sharp=[&](I total,int count){
   I mean=total/count;
   double y1=std::max(0.,std::min(upperpeak.l,std::max(peak.l,mean.l)));
   double y2=std::max(0.,std::min(upperpeak.h,std::max(peak.h,mean.h)));
   I y(y1,std::max(y1,y2));return (sqr(y)*hp((total-y)/(count-1),count-1)).h;
  };
  z.cc[N]=min(z.cc[N],sharp(I(N)*sig,N));
  for(int i=0;i<nb;i++)for(int j=0;j<nb;j++){
   if(d1[i].y.h<d2[j].y.l)continue;
   I gz=G2*pr1[i]*pr2[j],ez=E2*d1[i].f*d2[j].f;
   gz.h=min(gz.h,(I(1)+c*(I(N)*(I(1)+u)-sq(d1[i].y)-sq(d2[j].y))/k).h);
   I b=gz+x/(a*h)*(sq(a)*gz-ez);
   I raw=I(N)*sig-sq(I(1)-x*d1[i].y)-sq(I(1)-x*d2[j].y);
   double ub=hp(I(min(b.h,(raw/k).h)),k).h;
   if(d1[i].y.h<R.l)ub=min(ub,sharp(raw,k));
   upper=max(upper,ub);}
  z.cc[k]=min(z.cc[k],upper);
 }
 }
 bool signedok(){
  I e1=0,e2=0;
  for(auto &z:qu){if(z.mass==0)continue;if((I(z.sig1)*rr).h>=1)e1=e1+I(z.m1)*z.ra[N-1];e2=e2+I(z.m2)*z.ra[N-2];}
  I err=I(n*N)*eu*(A*e1+I(N-1)*sq(A)*e2);
  return Jp>err.h;
 }
 bool dtest(double dl,double dh){
  I d(max(0.,dl),min(1.,dh)),F2(2*max(0.,dl)-max(0.,dl)*max(0.,dl),2*min(1.,dh)-min(1.,dh)*min(1.,dh));
  F2=I(1)-sq(I(1)-d);
  I D=sqr(nonneg(sq(I(1)-A)+I(2)*A*eu-sq(A)*F2)),V=nonneg(uu+F2);
 // Schoenberg's centered variance inequality with the marked zero removed.
 // B = E|1/q|^2, var(1/q) >= var(q)/R^4 by the pairwise variance identity.
 I bUpper=I(1)+uu/(l*(I(1)+uu/(I(1)-l)));
 I bLower=I(1)+uu/rr;
 I B=I(1)+uu*(I(1)+I(2)*rr)/sq(rr);
 if(rr.l>1){
   I m=I(1)-uu/(rr-1.); m.l=max(l.l,m.l);
   if(m.l>0. && m.l<=m.h){
    I Vr=sq(rr-1.);
    bLower.l=max(bLower.l,(I(1)+uu/(rr*m)).l);
    if((uu+Vr).l>0)B.l=max(B.l,((uu/sq(rr)+Vr/sq(m))/(uu+Vr)).l);
   }
 }
 B.l=max(B.l,sq(bLower).l);
 I eLower(max(0.,max(elo,d.l)));
 I sUpper=bUpper-eLower/sq(rr);
 I lhs=B+V/(I(N-1)*powi(rr,4));
 if(lhs.l>(g.h*I(N)/n+I(2)*g.a*sUpper).h)return true;

  I capI=0;for(auto &z:qu)capI=capI+I(z.m1)*z.cc[N-2];
  I main=A*(I(1)-d)*P*Om,tail=D*qu.back().cc[N],aa=sq(A);
  std::vector<I> rem(qu.size()+1,I(0));
  for(int j=(int)qu.size()-1;j>=0;j--){const auto& z=qu[j];rem[j]=rem[j+1]+(I(z.t1)-z.t0)*z.cc[N];}
  I past=0;
  for(size_t j=1;j<qu.size();j++){
   const auto& prev=qu[j-1];const auto& z=qu[j];
   past=past+I(prev.m1)*prev.cc[N-2];
   I x=A*z.t0,di=sqr(nonneg(sq(I(1)-x)+I(2)*x*eu-sq(x)*F2));
   I head=min(z.cc[N],prev.cc[N]);
   I coeff=main+I(n)*A*(I(1)-d)*rem[j]+di*head;
   if((coeff+I(N)*aa*V*past).h<1)return true;
   I proportion=I(z.t0)*gma;
   // The radial product of (1-t+t r_i) is concave in its logarithm in t.
   // log P_t >= t log P, and also P_t >= 1-t(1-P_t?) is not used.
   I radialLoss=sq(g.a)*(I(1)-max(Pgamma,z.psmin));
   if((coeff+radialLoss+I(N)*aa*F2*past).h<1)return true;
  }

  if((main+tail+I(N)*aa*V*capI).h<1)return true;
  I rad=A*(I(1)-d)*Om*P+sq(g.a)*(I(1)-Pgamma);
  if((rad+tail+I(N)*aa*F2*capI).h<1)return true;
  
  I cy=A*sqr(V),cD[NN],yp[NN]; cD[0]=yp[0]=1;
  for(int j=1;j<=N;j++){cD[j]=cD[j-1]*D;yp[j]=yp[j-1]*cy;}
  I err=0;for(int j=2;j<=N;j++){I s=0;for(int k=j;k<=N;k++)s=s+I(comb[k][j])*cD[k-j];err=err+I(cj[j])*yp[j]*s;}
  if((powi(D,n)+A*(I(1)-d)*(I(P)*Om+err)).h<1)return true;

  if(gma.h<1&&cf.l>1e-12&&cs.l>1e-12){
   double emin=max(elo,max(0.,dl));I LB=I(Lhi)*angular_max(cphase,max(0.,(I(N)*emin).l));
   I er(emin,eu);
   I eta=A/(I(1)-g.a*mb);I umin=I(1)+I(N)*g.dl+I(N)*g.a*sq(g.dl)/2+I(N)*g.a*g.h*emin/2;
   double LA=(I(LaHi)*angular_max(caref,max(0.,(I(N)*emin).l))).h;
   if(umin.l>LA)return true;
   if(LA>0&&eta.h<1){
    I radius=umin/I(LA);double nom=(umin-eta*LA).l;
    if(nom>0){I denom=I(1)-eta*radius;
     if(denom.h>0){I ratio=(I(1)+mb)/(I(1)+g.a);double lo=(powi(ratio,N)*I(nom)/I(denom.h)).l;
      I tailabs=max(fabs(Cb.l),fabs(Cb.h));double upper=(tailabs*P*Om/n+Db*qu.back().cc[N]).h;
      if(lo>upper)return true;}}
   }

   auto abm=[&](I v,I w){return sqr(nonneg(sq(v+w)-I(2)*v*w*er-sq(w)*F2));};
   I H=D*LB/Db+abm(I(0)-Cb/(I(n)*Db),A*(I(1)+Cb/(I(n)*Db)))*P*Om;
   if(Cb.l>0){I alpha=I(n)*A*Db/Cb;H.h=min(H.h,(I(n)*A*(I(1)-d)*LB/Cb+abm(1,I(0)-A-alpha)*qu.back().cc[N]).h);}
   if((H+I(N)*aa*V*capI).h<1)return true;
   if((H+sq(g.a)*(I(1)-Pgamma)+I(N)*aa*F2*capI).h<1)return true;
  }

  if(gma.h>=1.0&&gma.l<=1.0){
   I y=I(1)+uu/(I(1)-l),b0(I(1).l,(I(1)+uu/(l*y)).h);
   b0.l=max(b0.l,(I(1)+uu/rr).l);
   if(rr.l>1){I z=I(1)-uu/(rr-1);z.l=max(z.l,l.l);b0.l=max(b0.l,(I(1)+uu/(rr*z)).l);}
   I pp=uu/(uu+sq(I(1)-l));
   I m3=pp/powi(l,3)+(I(1)-pp)/powi(y,3),cv=nonneg(m3-sq(b0));
   cv.h=min(cv.h,(sq(I(1)+l)*uu/powi(l,3)).h);
   I resid=sqr(nonneg(I(2)*d*cv)),k=sq(A)+g.h/n;
   I k0=A+(I(1)-A)*(k-A*b0),k1=A*(k-1+(I(1)-I(2)*A)*b0),k2=sq(A)*b0;
   bool everyE=true;
   for(int j=0;j<4;j++){I ep=((I(4-j)*max(elo,max(0.,dl))+I(j)*eu)/4);I e=(I(4-j-1)*max(elo,max(0.,dl))+I(j+1)*eu)/4;I ev(ep.l,e.h);
     I zz=nonneg(I(2)*(ev-d)+sq(d));
     I poly=sq(k0)+sq(k1)*zz+sq(k2)*sq(zz)+I(2)*k0*k1*ev+I(2)*k0*k2*(I(2)*sq(ev)-zz)+I(2)*k1*k2*zz*ev;
     I De=sqr(nonneg(sq(I(1)-A)+I(2)*A*ev-sq(A)*F2));
     I K=sqr(nonneg(poly))+A*De*resid;
     I H(max(K.l,(I(2)*A*De/n).l),max(K.h,(I(2)*A*De/n).h));
     I ini=I(P)*H;
     if((ini+I(N)*aa*V*capI).h<1)continue;
     if((aa+nonneg(H-aa)*P+I(N)*aa*F2*capI).h<1)continue;
     everyE=false;break;
   }
   if(everyE)return true;
  }
  return false;
 }
 bool allD(int k){if(gma.l<=1&&gma.h>=1&&signedok())return true;for(int j=0;j<k;j++)if(!dtest(low(eu*j/k),U(eu*(j+1)/k)))return false;return true;}
};

bool tests(const Info& g,int T,int D,int which,double e0,double e1,bool det,std::vector<unsigned char>& open){
 calc c(g,T,which,e0,e1);if(which==100&&c.signedok()){std::fill(open.begin(),open.end(),0);return true;}
 if(det)c.conc();bool ret=true;
 for(int i=0;i<D;i++){if(!open[i])continue;double dl=low(e1*i/D),dh=U(e1*(i+1)/D);
  if(c.dtest(dl,dh))open[i]=0;else ret=false;}
 return ret;
}
bool batch(const Info& g,int T,int D,double e0,double e1,bool deep,bool deter=true){
 std::vector<unsigned char> open(D,1);int shifts[]={100,75,55,90,40,30,20,12};
 std::array<std::unique_ptr<calc>,8> cache;
 auto use=[&](int j,bool det){
   if(!cache[j])cache[j]=std::make_unique<calc>(g,T,shifts[j],e0,e1);
   auto& c=*cache[j];
   if(shifts[j]==100&&c.signedok()){std::fill(open.begin(),open.end(),0);return true;}
   if(det)c.conc();
   bool ok=true;
   for(int i=0;i<D;i++)if(open[i]){
    double dl=low(e1*i/D),dh=U(e1*(i+1)/D);
    if(c.dtest(dl,dh))open[i]=0;else ok=false;
   }
   return ok;
 };
 for(int j=0;j<8;j++){if(!deep&&shifts[j]<50)continue;if(use(j,false))return true;}
 if(!deter)return false;
 for(int j=0;j<8;j++){if(!deep&&shifts[j]<40)continue;if(use(j,true))return true;}
 return false;
}

 I LX(I x){return I(iv::one(x.l,3,2),iv::one(x.h,2,2));}
 I EX(I x){return I(iv::one(x.l,3,0),iv::one(x.h,2,0));}
 void fixprofile(Info& g){
  I a=g.a,h=g.h,rr=g.R,u=g.u;
  I lp=I(-N)*u/(I(2)*rr);
  if(rr.l>1){
   I m=I(1)-u/(rr-1),t=u/(u+sq(rr-1));
   if(m.l>0){I logp=I(N)*(LX(m)+t*(LX(rr)-LX(m)));lp.h=min(lp.h,logp.h);}
  }
  g.P=min(g.P,EX(lp).h);
  I rootDistance=powi(I(1)+a,N-2)*(I(1)+sq(a));
  if((rootDistance*g.P).h<n){g.valid=false;return;}
  if(g.dl.l<=1e-6)return;
  auto ord=order_bounds(g);std::array<double,NN> yl{},yu{};
  for(int i=0;i<N;i++){yl[i]=1.;yu[i]=sq(a+h*ord[i]).h;}
  yl[0]=sq(I(max(1.,(h*rr-a).l))).l;
  auto contrad=[&](double e){
   I mean=sq(a)+I(2)*a*h*(I(1)-e)+sq(h)*(I(1)+u);
   I need=I(1)+I(N)*g.dl+I(N)*a*sq(g.dl)/2+I(N)*a*h*e/2;
   double lo=0.,hi=yu[0];
   for(int it=0;it<13;it++){double mid=(lo+hi)/2;I s=0;for(int i=0;i<N;i++)s=s+max(yl[i],min(mid,yu[i]));
    if(s.l>(I(N)*mean).h)hi=mid;else lo=mid;}
   I prod=1;for(int i=0;i<N;i++)prod=prod*max(yl[i],min(hi,yu[i]));
   return prod.h<sq(need).l;
  };
  double l=0.,r=1.;if(contrad(l)){g.valid=false;return;}
  if(contrad(r)){for(int j=0;j<12;j++){double m=(l+r)/2;if(contrad(m))r=m;else l=m;}g.eratio=min(g.eratio,(I(r)/g.dl).h);}
 }
bool attempt(region r,int level){
 auto g=prep(r);if(!g.valid)return true;fixprofile(g);if(!g.valid)return true;
 if(g.dl.h<=.00499&&r.u.h<=.09999)return true;
 auto eu=[&](){return g.eratio>=1e150?1.:min(1.,(I(g.eratio)*g.dl).h);};
 std::vector<unsigned char> open(4,1);if(tests(g,12,4,100,0,eu(),false,open))return true;
 enhance(g);double e=eu();if(batch(g,numT,numD,0,e,false,level>=3 || (r.r.h-r.r.l<1.6 && r.u.h-r.u.l<1.)))return true;
 if(level<6 && (r.r.h-r.r.l>1.2 || r.u.h-r.u.l>.8))return false;
 int pieces=3;for(int i=0;i<pieces;i++){double el=max(0.,(I(e)*i/pieces).l),eh=min(1.,(I(e)*(i+1)/pieces).h);if(!batch(g,numT,numD,el,eh,true))return false;}
 return true;
}
double worst[6]={};

bool contract(region& v){
 for(int it=0;it<3;it++){
  v.a.l=max(v.a.l,(I(v.r.l)/(I(N)-v.r.l)).l);
  if(v.a.l>v.a.h)return false;
  I lo=I(1)/(I(1)+v.a);
  v.r.h=min(v.r.h,min((I(N)*v.a/(I(1)+v.a)).h,(I(1)+sqr(I(N-1)*v.u)).h));
  v.r.l=max(v.r.l,(I(1)+v.u/(I(1)-lo)).l);
  if(v.r.l>v.r.h)return false;
  v.u.l=max(v.u.l,(sq(v.r-1)/(N-1)).l);
  v.u.h=min(v.u.h,((v.r-1)*(I(1)-lo)).h);
  if(v.u.l>v.u.h)return false;
 }
 return true;
}
void rec(region r,int depth,int maxd){
 cells++;if(!contract(r)||attempt(r,depth)){pass++;return;}
 if(depth>=maxd){fails++;if(fails<=12)printf("FAIL a %.10g %.10g R %.9g %.9g U %.9g %.9g\n",r.a.l,r.a.h,r.r.l,r.r.h,r.u.l,r.u.h);return;}
 double da=r.a.h-r.a.l, dr=(r.r.h-r.r.l)/25.,du=(r.u.h-r.u.l)/48.;
 if(da>=dr&&da>=du){double mid=(r.a.l+r.a.h)/2;auto s=r;r.a.h=s.a.l=mid;rec(r,depth+1,maxd);rec(s,depth+1,maxd);}
 else if(dr>=du){double mid=(r.r.l+r.r.h)/2;auto s=r;r.r.h=s.r.l=mid;rec(r,depth+1,maxd);rec(s,depth+1,maxd);}
 else{double mid=(r.u.l+r.u.h)/2;auto s=r;r.u.h=s.u.l=mid;rec(r,depth+1,maxd);rec(s,depth+1,maxd);}
}
int main(int ac,char**av){if(getenv("ORDER_N")){N=atoi(getenv("ORDER_N"));n=N+1;}if(N<13||N>40)return 2;int md=ac>1?atoi(av[1]):15;numT=ac>2?atoi(av[2]):32;numD=ac>3?atoi(av[3]):5;for(int i=0;i<NN;i++){comb[i][0]=comb[i][i]=1;for(int j=1;j<i;j++)comb[i][j]=comb[i-1][j-1]+comb[i-1][j];}for(int j=2;j<=N;j++){cj[j]=(j==2?1./(N-1):j==3?2./((N-2)*sqrt(N-1.)):j==N?1.:sqrt(po((double)N/j,j)*po((double)N/(N-j),N-j))/comb[N][j]);cj[j]=j==2?(I(1)/(N-1)).h:j==3?(I(2)/(I(N-2)*sqr(I(N-1)))).h:j==N?1.:(sqr(powi(I(N)/j,j)*powi(I(N)/(N-j),N-j))/comb[N][j]).h;}
 double al=ac>4?atof(av[4]):.25, ah=ac>5?atof(av[5]):1;
 auto start=region{I(al,ah),I(1,N*.5),I(0,(N*.5-1)*.5)};
 if(ac>9){start.r=I(atof(av[6]),atof(av[7]));start.u=I(atof(av[8]),atof(av[9]));}
 if(md<0){auto g=prep(start);printf("valid %d E %.6g e %.6g P %.8g J %.8g\n",g.valid,g.eratio,g.eratio*g.dl.h,g.P,g.jp);if(g.valid){calc c(g,numT);printf("signed %d all %d",c.signedok(),c.allD(numD));for(int k=0;k<numD;k++)printf(" %d",c.dtest(c.eu*k/numD,c.eu*(k+1)/numD));puts("");}return 0;}rec(start,0,md);printf("cells %lld pass %lld fails %lld\n",cells,pass,fails);}
