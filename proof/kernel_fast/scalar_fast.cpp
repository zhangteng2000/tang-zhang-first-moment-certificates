#include <memory>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "mpbounds.hpp"
using namespace iv;
using std::vector;
using Cell=std::pair<R,R>;
static R power(R u,int k){R z=1;while(k){if(k&1)z=z*u;k/=2;if(k)u=sq(u);}return z;}
static R meanIntegral(int nb,R l,int nk,R b,bool pref=true){
 // integral t times a product of nb+nk positive affine factors (1-t)+t*r
 int N=nb+nk;
 vector<R> eit(N+1);eit[0]=1;
 for(int i=0;i<N;++i){R v=i<nb?l:b;for(int j=i+1;j>=1;--j)eit[j]=eit[j]+v*eit[j-1];}
 R wt=pref?1/(R(N+1)*(N+2)):1/R(N+1),sum=0;
 for(int j=0;j<=N;++j){sum=sum+wt*eit[j];if(j<N)wt=wt*(j+(pref?2:1))/(N-j);}
 return sum;
}
#include "fast_elementary.hpp"
#ifdef TZ_FAST_RADIAL_COEFFS
#define meanIntegral efficientMeanIntegral
#endif
struct Check{
 int n;R s;int panels;unsigned long rows=0,leaves=0,fail=0;int maxDepth=0;
 int momentDepth=9;
 R traceWindow{-1,1};
 bool prepareOnly=false;
 vector<Cell> savedPoints;vector<double> savedSlopes;
 bool recordGaps=false,activeRecord=false;
 vector<R> gaps;
 vector<Cell> refp,negi;
 vector<double> rsl,isl;
 static vector<double> Slopes(const vector<Cell>& p){
  vector<size_t> v;vector<double> ss{0};
  for(size_t i=0;i<p.size();i++){
   auto[yi,ci]=p[i];
   while(v.size()>=2){
    auto[x0,c0]=p[v[v.size()-2]];auto[x1,c1]=p[v.back()];
    if((c1.h-c0.h)*(yi.h-x1.h)>(ci.h-c1.h)*(x1.h-x0.h))break;
    v.pop_back();
   }
   v.push_back(i);
  }
  for(size_t i=1;i<v.size();i++){auto[x0,c0]=p[v[i-1]];auto[x1,c1]=p[v[i]];if(x1.h>x0.h)ss.push_back((c1.h-c0.h)/(x1.h-x0.h));}
  return ss;
 }
 R upperAt(R y,const vector<Cell>&p,const vector<double>&v){
  double best=1e100;
  for(double m:v){
    double u=-1e300;for(auto [yk,ck]:p){u=std::max(u,(ck+R(m)*(y-yk)).h);if(u>best)break;}best=std::min(best,u);
  }return R(best);
 }
 static R halfPower(R b,int m){
  b=pos(b);
  R z=power(b,m/2);
  return m%2?z*rt(b):z;
 }
 bool shortIntegral(R a,R y,R ell,R x,R cap,R P){
  if(n<4 || a.l<=0 || x.l<=0)return false;
  int M=std::min(48,panels);
  R U=pos(y-sq(s)),step=rt(pos(U/(n-1)));
  R small=s-step,big=s+(n-1)*step;
  if(small.l<=0)return false;
  R h=1-sq(a);
  vector<R> edge(M+1),F(M),F1(M),F2(M),tail(M+1);
  for(int j=0;j<=M;j++)edge[j]=a*sq(R(j)/M);
  auto shape=[&](R t,int k){
   R u=a*t;
   R radial=(1+t*(big-1))*power(1+t*(small-1),n-1)/power(1+t*(ell-1),k);
   R g=pos(n*(s+a*x-1)-k*((1+a)*cap-1));
   R gap=pos(n*(h*y+2*a*x-1)-k*(h*sq(cap)+2*a*cap-1));
   R damp=(t*(1-t)*g+sq(t)*gap/2)/sq(1+t*(cap-1));
   R de=1+pos(damp)+sq(pos(damp))/2;
   radial=radial/de;
   R smallDel=sq(pos(1-u*cap));
   R average=1+(-2*u*n*x+sq(u)*n*y+k*(1-smallDel))/(n-k);
   R phys=P*power(1+a*(1-t),n-k)/power(ell,k);
   return upper(lo(lo(radial,halfPower(average,n-k)),phys));
  };
  for(int j=0;j<M;j++){
   R l=sq(R(j)/M),r=sq(R(j+1)/M),t(l.l,r.h);
   F[j]=shape(t,0);F1[j]=shape(t,1);F2[j]=shape(t,2);
  }
  for(int j=M-1;j>=0;j--)tail[j]=tail[j+1]+(edge[j+1]-edge[j])*F[j];
  // Integrate the inhomogeneous equations for F-exp(-n*mu*w)
  // and F-(1-mu*w)^n exactly on the initial part of the contour.
  double xmin=x.l,xmax=s.h;
  for(int k=0;k<5;k++){
   R mass(xmin+(xmax-xmin)*k/5.,k==4?xmax:xmin+(xmax-xmin)*(k+1)/5.);
   if(k==0)mass.l=xmin;
   bool eliminated=false;
   for(int j=M/4;j<=M;j+=std::max(1,M/12)){
    R A=edge[j];
    R costE=E(-n*x*A)+n*mass*(a*P/(n+1)+tail[j]);
    R ca=rt(pos(1-2*A*x+sq(A*mass)));
    R costC=power(ca,n+1)+(n+1)*mass*(a*P/(n+1)+tail[j]);
    bool dec=(A*sq(mass)).h<=x.l;
    for(int i=0;i<j;i++){
     R loU=edge[i],hiU=edge[i+1],du=(sq(hiU)-sq(loU))/2,span=pos(A-loU);
     if(costE.l<1){
      R w=lo(1+E(-n*x*pos(A-hiU)),n*mass*span);
      costE=costE+n*y*du*F1[i]*w;
     }
     if(dec&&costC.l<1){
      R den=rt(pos(1-2*hiU*s+sq(loU*mass)));
      R w=2;
      if(den.l>0){
       w=lo(1+power(lo(1,ca/den),n+1),(n+1)*mass*span/den);
      }
      costC=costC+n*pos(y-sq(mass))*du*F2[i]*w;
     }
    }
    if(costE.h<1||(dec&&costC.h<1)){eliminated=true;break;}
   }
   if(!eliminated)return false;
  }
  return true;
 }
 bool peel(R a,R y,R ell,R peak,R traceLo,R fullP){
  const int M=n-1;
  if(M<3 || a.l<=0 || peak.l<=0)return false;
  R h=1-sq(a), total=n*s-peak, avg=total/M;
  R second=n*y-sq(peak), variance=pos(second/M-sq(avg));
  if(avg.h<ell.l || (second/M-sq(avg)).h<0)return true;
  R cap=lo(peak,lo(total-(M-1)*ell,avg+rt(pos((M-1)*variance))));
  R real=hi((M-total)/(M*a),hi((1-h*second/M)/(2*a),(n*traceLo-peak)/M));
  if(real.l>avg.h)return true;
  R pRest=power(upper(avg),M);
  R t=rt(pos(variance/(M-1)));
  if((avg-t).l>0){
   R radau=(avg+(M-1)*t)*power(avg-t,M-1);
   pRest=lo(pRest,upper(radau));
  }
  R pp=lo(fullP,peak*pRest), exactEll=1/(1+a);
  R rawRatio=pp/((n+1)*power(exactEll,n));
  if((a*s+h*sq(exactEll)*(n-1+sq(rawRatio))/n).h<1)return true;
  double minv=std::max(0.,real.l), maxv=avg.h;
  for(int vv=0;vv<4;vv++){
   double l=minv+(maxv-minv)*(vv/4.),u=minv+(maxv-minv)*((vv+1)/4.);
   R v(vv==0?minv:l,vv==3?maxv:u);
   R divisor=(n+1)*v-peak;
   if(divisor.l<=0)return false;
   R Mbeta=n*v*peak/divisor;
   R left=n*peak/(n+1), right=0;
   bool hasDisk=((n+1)*real-peak).l>0;
   if(hasDisk)right=n*real*peak/((n+1)*real-peak);
   auto weight=[&](R x){
    R b=1+x*Mbeta;
    if(hasDisk)b=lo(b,hi(1+x*left,x*right-1));
    return upper(b);
   };
   R gend=pos(1-2*a*real+sq(a)*second/M);
   R end2=power(gend,M/2);if(M%2)end2=end2*rt(gend);
   R end=lo(pRest,end2);
   R cost=a*n*sq(v)*pp/divisor+rt(pos(1-2*a*real+sq(a*v)))*weight(a)*end;
   if(cost.h>=1)return false;
   R wvar=pos(second-M*sq(v)), integral=0;
   int K=std::min(panels,72);
   for(int k=0;k<K;k++){
    R tl=sq(R(k)/K),th=sq(R(k+1)/K),tau(tl.l,th.h),xx=a*tau;
    R radial=power(pos(1+tau*(total-2*ell-(M-2))/(M-2)),M-2);
    R remain=pos((M-2-2*xx*(M*real-2*cap)+sq(xx)*(second-2*sq(ell)))/(M-2));
    R prod=power(remain,(M-2)/2);if((M-2)%2)prod=prod*rt(remain);
    integral=integral+sq(a)*(sq(th)-sq(tl))/2*weight(xx)*lo(radial,prod);
   }
   if((cost+wvar*integral).h>=1)return false;
  }
  return true;
 }
 bool scalar(R a,R y,R ell){
  R h=1-sq(a),base=1+n*h*(1-a*lo(s,upper(traceWindow))/2);
  if(h.l<=0||a.l<=0)return false;
  R x=hi((1-s)/a,((E(2*L(base)/n)-1)/h+1-h*y)/(2*a));
  x=hi(x,lower(traceWindow));
  R delta=1-a;
  for(int i=0;i<4;i++){
   R loss=(h*(y+n*sq(1-a*lower(x)/2))/3-delta)/a;
   x=hi(x,lower(1-loss));
  }
  if(x.l>traceWindow.h)return true;
  R r=lo(s+rt(pos((n-1)*(y-sq(s)))),n*s-(n-1)*ell);
  R P=power(s,n)*E(-n*pos(y-sq(s))/(2*s*r));
  R U=pos(y-sq(s)),tt=rt(pos(U/(n-1))),lr=pos(s-tt),RR=s+(n-1)*tt;
  P=lo(P,upper(RR*power(lr,n-1)));
  // A small product of the source reciprocal moduli bounds their squared sum.
  R exactEll=1/(1+a), rawProduct=P/((n+1)*power(exactEll,n));
  R sourceSecond=sq(exactEll)*(n-1+sq(rawProduct))/n;
  if((a*s+h*sourceSecond).h<1)return true;
  R hyperB=(sq(R(n+1))+sq(n*a)-1)/(n*(n+1)*a);
  R gamma=2/(hyperB+rt(pos(sq(hyperB)-4)));
  R scale=1-a*gamma, shift=a*scale/(1+(n+1)*scale);
  R budgetH=0, uniformH=0;
  bool hyper=gamma.l>0 && scale.l>0 && (1-shift*RR).l>0 && lr.l>0;
  if(hyper){
   auto hyperRadial=[&](R r){return L((gamma+scale*r)/(1-shift*r));};
   budgetH=hyperRadial(RR)+(n-1)*hyperRadial(lr)-L(1+n*scale);
   if(budgetH.h<0)return true;
   uniformH=lower(shift/sq(1+shift*r));
   R cost=uniformH+gamma*scale/sq(gamma+scale*r);
   x=hi(x,s-budgetH/(n*cost));
   if(x.l>s.h)return true;
  }
  R refl=lo(upperAt(y,refp,rsl),upper((a+h*RR)*power(a+h*lr,n-1)));
  if(refl.h<base.l)return true;
  x=hi(x,s-sq(a+h*r)*L(refl/base)/(a*h*n));
  if(x.l>s.h)return true;
  std::vector<R> rr(n),caps(n);
  for(int j=0;j<n;j++){
   rr[j]=upper(lo(s+rt(pos(U*R(n-1-j)/(j+1))),ell+n*(s-ell)/(j+1)));
   caps[j]=upper(pos(lo(2*rr[j],rr[j]+(h*sq(rr[j])-1)/(2*a))));
  }
  R budget=upper(L(refl/base));
  double lowerx=x.l,upperx=std::min(s.h,traceWindow.h);
  for(int rep=0;rep<8;rep++){
   double cand=(lowerx+upperx)/2;R energy=n*(s-R(cand)),cost=0;
   // required log loss at a given deficit, using a dual slope u.
   R bot=0;
   for(int j: {0,n/8,n/4,n/2,n-1}){
    if(j<0||j>=n)continue;
    R slope=lower(a*h/sq(a+h*rr[j]));
    R Q=slope*energy;
    for(int k=0;k<n;k++){
     R basew=lower(a*h/sq(a+h*rr[k]));
     if(basew.l>=slope.h)break;
     // tangent s - C at optimum delta. integral yields nonnegative minimum cost
     R rat=basew/slope;
     R loss=lo((slope-basew)*caps[k],(1/rat-1+L(rat))/2);
     Q=Q-pos(loss);
    }
    bot=hi(bot,lower(Q));
   }
   bool reject=bot.l>budget.h;
   if(!reject && hyper){
    R botH=0;
    for(int j:{0,n/8,n/4,n/2,n-1}){
     R slope=lower(gamma*scale/sq(gamma+scale*rr[j]));
     R Q=(slope+uniformH)*energy;
     for(int k=0;k<n;k++){
      R wk=lower(gamma*scale/sq(gamma+scale*rr[k]));
      if(wk.l>=slope.h)break;
      R rat=wk/slope;
      Q=Q-pos(lo((slope-wk)*caps[k],(1/rat-1+L(rat))/2));
     }
     botH=hi(botH,lower(Q));
    }
    reject=botH.l>budgetH.h;
   }
   if(reject)lowerx=cand;else upperx=cand;
  }
  x=hi(x,R(lowerx));
  R ilo=-upperAt(y,negi,isl);
  R total=0,two=0;
  R allg=n*(s-1+a*x), single=pos((1+a)*r-1);
  R g1=pos(allg-single),g2s=pos(allg-2*single);
  auto damp=[](R x){return 1/(1+x+sq(x)/2);};
  for(int i=0;i<panels;++i){
   R t(R(i)/panels); R th=R(i+1)/panels;
   R d=1+(-2*a*t*n*x+sq(a*th)*n*y+1-sq(pos(1-a*r*th)))/(n-1);
   R g=pos(d);
   R val=power(g,(n-1)/2);if((n-1)%2)val=val*rt(g);
   R rad=power(pos(1+R(t.l,th.h)*(n*(s-1)+1-ell)/(n-1)),n-1);
   R dt=(sq(th)-sq(t))/2;
   R coef=pos(t*(1-th))/sq(1+R(t.l,th.h)*(r-1));
   total=total+lo(val,rad*damp(coef*g1))*dt;
   if(n>2){
    R g2=pos(1+(-2*a*t*n*x+sq(a*th)*n*y+2-2*sq(pos(1-a*r*th)))/(n-2));
    R f2=power(g2,(n-2)/2);if((n-2)%2)f2=f2*rt(g2);
    R rd=power(pos(1+R(t.l,th.h)*(n*(s-1)+2*(1-ell))/(n-2)),n-2);
    two=two+lo(f2,rd*damp(coef*g2s))*dt;
   }
  }
  if((sq(a)*n*y*total+(1+a*n*s/(n+1))*P).h<1)return true;
  if(n<=2)return false;
  R cm=rt(pos(1-2*a*x+sq(a*s)));
  R PP=lo((n*a*cm+rt(pos(1+2*n*a*s+sq(n*a*s))))*P/(n+1),(cm+a*s)*P);
  if((PP+sq(a)*n*pos(y-sq(x))*two).h<1)return true;
  R pc=pos(rt(pos(1-2*a*x+sq(a*s)))+a*s-sq(a)*s);
  if((sq(a)*(1-(n+1)*(1-s)*ilo)+pc*P+sq(a)*n*pos(sq(s)-sq(x))*two).h<1)return true;
  if(shortIntegral(a,y,ell,lower(x),r,P))return true;
  if((s-ell).l<=0 || n<4)return false;
  R lowPeak=s+U/(s-ell);
  if(lowPeak.l>r.h)return true;
  int pieces=8;
  for(int j=0;j<pieces;j++){
   double pl=lowPeak.l+(r.h-lowPeak.l)*(double(j)/pieces);
   double ph=lowPeak.l+(r.h-lowPeak.l)*(double(j+1)/pieces);
   if(!peel(a,y,ell,R(j==0?lowPeak.l:pl,j+1==pieces?r.h:ph),x,P))return false;
  }
  return true;
 }
 bool goY(R a,R y,R ell,const vector<Cell>&pt,const vector<double>&sl,int depth){
  ++leaves;
  for(double beta:sl){
   bool good=true;
   for(auto [yk,ck]:pt)if((ck+R(beta)*(y-yk)).h>=1){good=false;break;}
   if(good)return true;
  }
  if(scalar(a,y,ell))return true;
  if(depth<=0){
   if(activeRecord){
    if(!gaps.empty()&&gaps.back().h==y.l)gaps.back().h=y.h;
    else gaps.push_back(y);
   }
   if(std::getenv("TZ_SHOW_MOMENT") && fail<2)printf("moment a=%.10f..%.10f Y=%.10f..%.10f\n",a.l,a.h,y.l,y.h);
   return false;
  }
  double mid=(y.l+y.h)/2;
  bool left=goY(a,{y.l,mid},ell,pt,sl,depth-1);
  if(!left&&!activeRecord)return false;
  bool right=goY(a,{mid,y.h},ell,pt,sl,depth-1);
  return left&&right;
 }
 bool row(R a){
  ++rows;R h=1-sq(a),de=1-a,c=(1+a)*s-1;
  if(power((1+a)*s,n).h<n+1)return true;
  R u=1+pos(de)*pos(c),v=1,S=0;
  for(int j=0;j<n;++j){S=S+v;v=v*u;}
  if((c*S/n).h<((1+a)*(1-a*s/2)).l)return true;
  R ell=lower(1/(1+a)); if(ell.l>=s.h)return true;
  vector<Cell> pt;vector<size_t> hull;refp.clear();negi.clear();
  for(int k=n;k>=1;--k){
   R b=ell+n*(s-ell)/k;
   R yk=((n-k)*sq(ell)+k*sq(b))/n;
   R pk=power(ell,n-k)*power(b,k);
   R I=k*sq(b)*meanIntegral(n-k,ell,k-1,b);
   if(k<n)I=I+(n-k)*sq(ell)*meanIntegral(n-k-1,ell,k,b);
   R ck=(1+a*n*s/(n+1))*pk+sq(a)*I;
   pt.push_back({yk,ck});
   refp.push_back({yk,power(a+h*ell,n-k)*power(a+h*b,k)});
   negi.push_back({yk,-meanIntegral(n-k,ell,k,b,false)});
   while(hull.size()>=2){
    auto [x0,f0]=pt[hull[hull.size()-2]];auto[x1,f1]=pt[hull.back()];
    if((f1.h-f0.h)*(yk.h-x1.h)>(ck.h-f1.h)*(x1.h-x0.h))break;
    hull.pop_back();
   }
   hull.push_back(pt.size()-1);
  }
  vector<double>sl{0};
  for(size_t i=1;i<hull.size();++i){
   auto [x0,c0]=pt[hull[i-1]];auto [x1,c1]=pt[hull[i]];
   if(x1.h>x0.h)sl.push_back((c1.h-c0.h)/(x1.h-x0.h));
  }
  rsl=Slopes(refp);isl=Slopes(negi);if(prepareOnly){savedPoints=pt;savedSlopes=sl;return false;}return goY(a,{sq(s).l,pt.back().first.h},ell,pt,sl,momentDepth);
 }
 void goA(R a,int depth){
  activeRecord=recordGaps&&depth>=maxDepth;
  if(activeRecord)gaps.clear();
  if(row(a))return;
  if(depth>=maxDepth){
   if(activeRecord)for(R y:gaps)printf("GAP %d %a %a %a %a\n",n,a.l,a.h,y.l,y.h);
   if(fail++<2)printf("OPEN N=%d a=[%.8f,%.8f]\n",n,a.l,a.h);
   return;
  }
  double mid=(a.l+a.h)/2;goA({a.l,mid},depth+1);goA({mid,a.h},depth+1);
 }
};

extern "C" __declspec(dllexport) int tz_scalar(int N,double al,double ah,double sl,double sh,
      double yl,double yh,double xl,double xh,int panels){
 try{
  struct Entry {
      int n,panels;
      double al,ah,sl,sh;
      unsigned long long stamp;
      bool entire;
      std::unique_ptr<Check> model;
  };
  static thread_local vector<Entry> entries;
  static thread_local unsigned long long epoch=0;
  if(N<5||yl>yh||xl>xh||al>ah||sh<=0)return -1;
  R a(al,ah),s(sl,sh),y(yl,yh);
  Entry* pick=nullptr;
  for(auto& e:entries)if(e.n==N&&e.panels==panels&&e.al==al&&e.ah==ah&&e.sl==sl&&e.sh==sh){pick=&e;break;}
  ++epoch;
  if(!pick){
      auto candidate=std::make_unique<Check>(Check{N,s,panels});
      candidate->prepareOnly=true;
      bool entire=candidate->row(a);
      if(!entire&&candidate->savedPoints.empty())return -1;
      Entry fresh{N,panels,al,ah,sl,sh,epoch,entire,std::move(candidate)};
      if(entries.size()<128){entries.push_back(std::move(fresh));pick=&entries.back();}
      else{
          pick=&*std::min_element(entries.begin(),entries.end(),[](const Entry&a,const Entry&b){return a.stamp<b.stamp;});
          *pick=std::move(fresh);
      }
  }
  pick->stamp=epoch;
  if(pick->entire)return 1;
  auto& c=*pick->model;
  if(y.h<sq(s).l||y.l>c.savedPoints.back().first.h)return 1;
  for(double beta:c.savedSlopes){
   bool ok=true;
   for(auto pair:c.savedPoints)if((pair.second+R(beta)*(y-pair.first)).h>=1){ok=false;break;}
   if(ok)return 1;
  }
  c.traceWindow={xl,xh};
  return c.scalar(a,y,lower(1/(1+a)))?1:0;
 }catch(...){return -1;}
}

extern "C" __declspec(dllexport) int tz_beta_check(int u,double ll,double lh,int v,double bl,double bh,int pref,double* out) {
    try{
        R result=efficientMeanIntegral(u,R(ll,lh),v,R(bl,bh),pref!=0);
        out[0]=result.l;out[1]=result.h;return 0;
    }catch(...){return -1;}
}
