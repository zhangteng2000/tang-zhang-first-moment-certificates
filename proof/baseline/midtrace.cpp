#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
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
constexpr int Mexp=256, last=72*Mexp;
static std::array<I,last+1> tab;
static void init_exp(){for(int i=0;i<=last;i++){I dx=I(i)/(Mexp*1048576.);I l=1-dx,h=1/(1+dx);for(int j=0;j<20;j++){l=sq(l);h=sq(h);}tab[i]=I(max(0.,l.l),min(1.,h.h));}}
static I negexp(I x){
 double a=max(0.,x.l),b=max(0.,x.h);
 int k=(a>=72?last:int(std::floor(a*Mexp)));
 int m=(b>=72?last:int(std::floor(b*Mexp)));
 I da=I(a)-I(k)/Mexp,db=I(b)-I(m)/Mexp;
 I up=a>=72?I(tab[last].h):tab[k]*(1-da+sq(da)/2);
 I down=b>=72?I(0):tab[m]*(1-db);
 return I(max(0.,down.l),min(1.,up.h));
}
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

static I psipt(double x){
 if(x<=-1)return I(0,1e15);
 if(std::abs(x)<.01){
  I t=x,p=I(1)/10;for(int k=9;k>=2;k--)p=I(1)/k-t*p;
  return p+I(-2e-18,2e-18);
 }
 return (I(x)-logpt(1+x))/sq(I(x));
}
static I psi(I x){return I(psipt(x.h).l,psipt(x.l).h);}

struct Box { I a,b,d,q; }; // b=N^(-1/2); d^2 is the normalized chord variance.
static I externalX,externalBe,externalProduct,externalPeak;
struct Data {
 I a,b,d,q,be,H,A,P,R,sigma,ell,cost,neg,pair,pr,lg,peak,peak2,m3,dweighted,ecap,gt,gs; bool empty,locked=false;
 explicit Data(Box z):a(z.a),b(z.b),d(z.d),q(z.q){
  empty=false; q=meet(q,I(max(0.,(1-sq(d)).l),1)); if(q.l>q.h){empty=true;return;}
  be=meet(meet(1-sq(a*d),I(sq(b).l,1)),externalBe);if(be.l>be.h){empty=true;return;}
  H=1/(b*root(be));A=a*H;ell=1/(1+a);I ad=A*d;
  P=minval(1,(1+ad)*negexp(ad));R=minval(1,1/H+a*d);
  // Largest certified lower multiple of 1/16 for log(1+N(1-a)).
  I inv=1/(1+(1-a)/sq(b));
  int il=0,ir=16*16;
  while(ir-il>1){int m=(ir+il)/2;if(tab[m*16].l>=inv.h)il=m;else ir=m;}
  I N0=1/sq(b),h0=1-sq(a),NoverH=N0/H;
  I ell0=1/(1+a),reserve=(1+a/2)/(sq(1+a)*(1-a/2));
  I R0=N0*a*ell0+ell0-reserve;
  if((be-1/(ell0+(1-ell0)*R0)).h<0 || (h0*q-be).l>0){empty=true;return;}
  be=meet(be,I((1/(ell0+(1-ell0)*R0)).l,1));H=1/(b*root(be));A=a*H;ad=A*d;
  I loglow=logint(1+h0*N0*(1-a*externalX/2));lg=loglow;
  sigma=maxval(A*q/2,maxval(A*(1-sq(d))/2+loglow/((1-sq(a))*A),loglow/((1+a)*A)));
  cost=1/((1-a)*H);neg=pos(sq(d)-1+q);
  peak=minval(d,(a/H+root(1/sq(H)+(1-sq(a))*neg))/(1-sq(a)));
  peak=minval(peak,minval((R0-1)/A,(I(externalPeak.h)-1/H)/a));
  if(peak.h<0){empty=true;return;}
  R=minval(1,1/H+a*peak);
  peak2=minval(peak,cost);dweighted=peak2;
  if(q.l>0){
   I r1=1+root(pos((1-be)/be))*root(pos(be/(h0*q)-1));
   I r2=(1+a*root(pos(1-h0*q/be)))/h0;
   dweighted=minval(dweighted,pos(minval(r1,r2)-1)/A);
  }
  ecap=minval(sq(cost),1/((1-sq(a))*sq(H)));
  // Solve sigma >= f(sigma) from the trace-sensitive reflected determinant.
  double ls=0,us=NoverH.h;
  for(int j=0;j<10;j++){
   double t=(ls+us)/2;I m=logint(1+h0*maxval(N0*(1-a/2),N0-a*H*t/2));
   I bb=2*m/N0, ex=1+bb*(1+bb*(.5+bb*(I(1)/6+bb/24)));
   I f=(N0*(ex-sq(a))-sq(h0*H))/(2*h0*A);
   f=maxval(f,maxval(m/((1+a)*A),A*(1-sq(d))/2+m/(h0*A)));
   if(f.l>t)ls=t;else us=t;
  }
  sigma=maxval(sigma,I(ls));
  P=minval(P,negexp(sq(ad)/(2*(1+I(2)/3*peak*A))));
  pair=pos(1-sq(R));pr=a*P;
  m3=minval(R,(1+2*sq(a*d))/H+a*sq(a*d)*peak);
  I h=1-sq(a), N=1/sq(b), f=2*lg/N;
  I J=1+f*(1+f*(.5+f*(I(1)/6+f/24)));
  sigma=maxval(sigma,(N*(J-sq(a))-sq(h*H))/(2*h*A));
  I rmax=1+a*H*peak;
  if((1+a).l*rmax.l>1.0000001)sigma=maxval(sigma,A*(q/2+neg/((1+a)*rmax-1)));
  // The reflected derivative bound also involves its trace.
  for(int rep=0;rep<2;rep++){
   I muLow=h*(1-a/2), inv=1/(1+N*muLow);
   int il=0,ir=256;while(ir-il>1){int k=(ir+il)/2;if(tab[k*16].l>=inv.h)il=k;else ir=k;}
   lg=maxval(lg,I(il)/16);
  }
 
 }
};
static I thirdmax(const Data& z){
 return (z.peak*z.neg+z.ell/z.H*z.q+2*z.a*sq(z.d)/z.H)/(1-sq(z.a));
}
static I thirdmin(const Data& z){
 return (z.cost*z.neg-z.dweighted*z.q+2*z.a*sq(z.d)/z.H)/(1-sq(z.a));
}
static I top3(const Data& z,I top){
 if(top.l<=0)return 0;
 I v=sq(z.d*z.b),rad=sq(z.d)*(top-v/top);
 return pos(rad-thirdmax(z));
}
static I bottom3(const Data& z){
 I bot=z.ell/z.H,rad=sq(z.d)*(sq(z.d*z.b)/bot-bot);
 return pos(thirdmin(z)-rad);
}
static I lup(const Data& z,I t){
 I var=sq(z.d*z.b),top=z.peak;
 if(top.l<=0)return I(0,1);
 I aux=minval(var/top,z.ell/z.H);
 I coef=(top*psi(top*t)+aux*psi(-1*aux*t))/(top+aux);
 I up=negexp(sq(z.d*t)*coef+t*sq(t)*top3(z,top)/(3*sq(1+I(.75)*t*top)));
 if(z.locked){I x=z.gt*t,v=z.gs*t;up=minval(up,negexp(sq(x)*psi(x)+sq(v)*psi(v)));}
 return up;
}
static void refine(Data& z) {
 if(z.empty)return;
 I h=1-sq(z.a),r0=1/(1-z.a),rmax=1+z.A*z.peak;
 I Bp=z.a*z.q/(z.be*(1-z.a)),Bm=z.a*z.neg/(z.be*(1-z.a));
 I pr=1;
 if((rmax-r0).l>0)pr=1-Bm/(rmax-r0);
 if(pr.h<=0 && z.q.l>0){z.empty=true;return;}
 if(pr.h>0){
  I upper=r0-Bp/pr.h;
  z.dweighted=minval(z.dweighted,pos(upper-1)/z.A);
 }
 z.peak=I(z.peak.h);z.peak2=I(z.peak2.h);z.dweighted=I(z.dweighted.h);
 z.R=I(z.R.h);z.ecap=I(z.ecap.h);z.m3=I(z.m3.h);z.sigma=I(z.sigma.l);
 z.m3=minval(z.m3,(1+2*sq(z.a*z.d))/z.H+z.a*sq(z.a)*thirdmax(z));
 z.P=I(minval(z.P,lup(z,z.A)).h);z.pr=z.a*z.P;
}
// Positive disk-angle charge and independent angular charge on d>m.
static I overcharge(const Data& z,I t){
 I den=z.peak*(1+z.a)+1/z.H;
 I v=t*pos((1-z.a)*z.peak-1/z.H)/(1+z.peak*t);
 return t*z.neg/(den*(1+z.peak*t))*(1+v*(.5+v*(I(1)/3+v/4)));
}
static I couple(I V,I up,I ua,I qp,I qm){
 I A=negexp(qp),B=negexp(qm);
 return pos(maxval(pos(V-up)*(1-A)+A*pos(V-ua)*(1-B),
      pos(V-ua)*(1-B)+B*pos(V-up)*(1-A)));
}
static I logDamping(const Data& z,I t,I u,I den){
 I mx=logint(z.a+(1-sq(z.a))*(1+z.A*z.peak));
 I dw=minval(z.peak,z.d*root(pos(mx/z.lg-sq(z.b))));
 return sq(u)*z.lg/((1-sq(z.a))*sq(1+dw*t));
}
static I ldown(const Data& z,I t){
 I var=sq(z.d*z.b),top=z.ell/z.H,aux=var/top;
 I coef=(top*psi(-1*top*t)+aux*psi(aux*t))/(top+aux);
 return negexp(pos(sq(z.d*t)*coef-t*sq(t)*bottom3(z)/(3*(1+I(.75)*t*z.peak)*sq(1+I(.75)*t*aux))));
}
static I m2lo(const Data& z,I t){
 if(z.peak.l<=0)return sq(z.d)/(1+z.peak*t);
 I other=minval(z.ell/z.H,sq(z.d*z.b)/z.peak);
 return sq(z.d)/((1+z.peak*t)*maxval(1-other*t,1-z.a*z.ell))+t*top3(z,z.peak)/sq(1+z.peak*t);
}
static I m2hi(const Data& z,I t){
 I low=z.ell/z.H,other=sq(z.d*z.b)/low;
 return sq(z.d)/(maxval(1-low*t,1-z.a*z.ell)*(1+other*t))-t*bottom3(z)/((1+z.peak*t)*sq(1+other*t));
}
static int panels=64;
struct Node { I u,t,len,cap,base,loggauss,prod,gaussfull; };
static double first(const Data& z,I end,I mean,int mode,double center=0,I meanlo=0){
 // mode=0 whole segment; 1 small centroid (mean is cutoff); 2 shifted.
 I extra=0, endP;
 if(mode==1||mode==3){
  I V=sq(z.a*z.d)/z.be,d=1-z.ell,R=1+V/d,weight=V/(sq(d)+V);
  I inv=weight/sq(z.ell)+(1-weight)/sq(R);
  I eps=pos(maxval(1+sq(z.a)*(1-2*mean)-inv,
    sq(z.a)*(1-2*mean-(1+z.a)*(3+z.a)*sq(z.d)/z.be)));
  if(eps.l>1)return -1;
  extra=pos(maxval(1-root(pos(1-z.ell*eps)),1-root(pos((1-eps)/z.be))))/sq(z.b);
 }
 I scaled=z.A*end;
 I endcap=(1+z.d*scaled)*negexp(z.d*scaled);
 endP=exp_cap(-1*z.sigma*scaled+sq(scaled)/2,endcap);
 if(mode<2)endP=minval(endP,z.P);
 if(mode==1||mode==3)endP=minval(endP,negexp(end*extra));
 I endang=scaled*z.A*pos(1-end)*z.q/(2*sq(1+z.peak2*scaled));
 endP=minval(endP,endcap*negexp(endang+overcharge(z,scaled)));
 endP=minval(endP,negexp((I(8)/9)*z.lg*sq(end)+endang));
 if(mode<2)endP=minval(endP,negexp((I(8)/9)*z.lg));
 I factor=1;
 if(mode==3 && end.l<1){
    I dx=(1-end)*z.a, Z=z.a*(meanlo*(1+sq(z.b))-sq(z.b));
    I exponent=dx*(dx/2-Z)/sq(z.b);
    if(exponent.h>=8)return 100;
    factor=exp_cap(exponent,3500);
 }
 I total=endP+end*z.pr*factor*minval(1,root(pos(2*externalX/z.a)))/(1+sq(z.b));
 I centextra=0;
 if(center>0){
  if(center*z.R.h>=.96)return 100;
  centextra=center*z.m3/(1-center*z.R);
  total=total+(1+centextra)*center*end*z.a*z.H*sq(z.b)*z.P*factor;
 }
 for(int i=0;i<panels;i++){
  // Panels have endpoints end*(i/panels)^2; t times dt integrated exactly.
  I left=sq(I(i)/panels),right=sq(I(i+1)/panels);
  I u=end*I(left.l,right.h),t=z.A*u;
  I cap=(1+z.d*t)*negexp(z.d*t)/(1-u*z.a*z.ell);
  if(mode==1||mode==3)cap=exp_cap(u*(1-extra),cap);
  I gauss=t*(-1*z.sigma+t/2)+minval(.5,t*z.R);
  I k=t*z.A*pos(1-u)/(2*sq(1+z.peak2*t)),ang=k*pos(z.q-minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H))));
  I base=(1+z.d*t)*negexp(z.d*t), un=1-u*z.a*z.ell;
  base=minval(base,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  cap=minval(cap,base/un*negexp(ang));
  I flo=negexp((I(8)/9)*z.lg*sq(u));
  cap=minval(cap, flo*exp_cap(u*z.a*z.ell,2)*negexp(ang));
  I kw=t*z.A*pos(1-u)/(2*sq(1+z.dweighted*t));
  I allcharge=kw*z.q, single=z.A*t*pos(1-u)*z.ecap/(2*sq(un));
  ang=maxval(ang,pos(allcharge-single));
  base=minval(base,lup(z,t));cap=minval(cap,base/un*negexp(ang));
  I upper=exp_cap(gauss,cap);
  I den=1+z.peak*t;
  I g=pos(t*(1-u)*z.sigma/sq(den));
  I err=maxval(1-negexp(g),g/(1+g));
  I V=minval(1,z.be+sq(z.a*(1-u))*m2hi(z,t));
  I Vlo=z.be+sq(z.a*(1-u))*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I gplus=g+logDamping(z,t,u,den);
  I loss=maxval(vt*(1-negexp(allcharge)),maxval(z.pair/den,pos(Vlo-vlarge))*(1-negexp(gplus)));
  loss=maxval(loss,(z.be+sq(z.a*(1-u)*z.d)/den)*(1-negexp(ang)));
  I qm=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  loss=maxval(loss,couple(Vlo,up,vlarge,allcharge,qm));
  I singleupper=upper;
  upper=minval(upper,base*pos(V-loss));
  upper=minval(upper,flo*exp_cap(u*z.a*z.ell,2)*pos(1-z.pair*err));
  if(center>0){
   I absct=root(sq(t-center));
   total=total+scaled*(right-left)*absct*(upper+centextra*singleupper);
  }else total=total+sq(scaled)*(sq(right)-sq(left))/2*upper;
  if(total.h>1 && i==panels-1)break;
 }
 return total.h;
}
static double allcenter(const Data& z,I end,I mean,int mode,double center=0,I meanlo=0){
 // mode=0 whole segment; 1 small centroid (mean is cutoff); 2 shifted.
 I extra=0, endP;
 if(mode==1||mode==3){
  I V=sq(z.a*z.d)/z.be,d=1-z.ell,R=1+V/d,weight=V/(sq(d)+V);
  I inv=weight/sq(z.ell)+(1-weight)/sq(R);
  I eps=pos(maxval(1+sq(z.a)*(1-2*mean)-inv,
    sq(z.a)*(1-2*mean-(1+z.a)*(3+z.a)*sq(z.d)/z.be)));
  if(eps.l>1)return -1;
  extra=pos(maxval(1-root(pos(1-z.ell*eps)),1-root(pos((1-eps)/z.be))))/sq(z.b);
 }
 I scaled=z.A*end;
 I endcap=(1+z.d*scaled)*negexp(z.d*scaled);
 endP=exp_cap(-1*z.sigma*scaled+sq(scaled)/2,endcap);
 if(mode<2)endP=minval(endP,z.P);
 if(mode==1||mode==3)endP=minval(endP,negexp(end*extra));
 I endang=scaled*z.A*pos(1-end)*z.q/(2*sq(1+z.peak2*scaled));
 endP=minval(endP,endcap*negexp(endang+overcharge(z,scaled)));
 endP=minval(endP,negexp((I(8)/9)*z.lg*sq(end)+endang));
 if(mode<2)endP=minval(endP,negexp((I(8)/9)*z.lg));
 I factor=1;
 if(mode==3 && end.l<1){
    I dx=(1-end)*z.a, Z=z.a*(meanlo*(1+sq(z.b))-sq(z.b));
    I exponent=dx*(dx/2-Z)/sq(z.b);
    if(exponent.h>=8)return 100;
    factor=exp_cap(exponent,3500);
 }
 I total=endP+end*z.pr*factor*minval(1,root(pos(2*externalX/z.a)))/(1+sq(z.b));
 const int nc=7;
 double cs[nc]={0,.25,.5,.75,1,1.25,1.5};
 I cc[nc],W[nc],best[nc],endextra[nc];
 I u0=1/z.H,var=sq(z.a*z.d*z.b);
 I g=I((z.R-u0).h);
 for(int j=0;j<nc;j++){
  cc[j]=cs[j];
  if(cs[j]*z.R.h>=.96){W[j]=1e20;best[j]=1e20;continue;}
  I c=cc[j];
  W[j]=1+c*z.m3/(1-c*z.R);
  if(g.l>1e-9){
     I f=var/g,rlo=u0-f,rhi=u0+g;
     if((1-c*rhi).l>.02){
       I m3=u0*(1+2*sq(z.a*z.d))+(g-f)*sq(z.a*z.d);
       W[j]=minval(W[j],1+c*(m3-c*rlo*rhi)/((1-c*rlo)*(1-c*rhi)));
     }
  }
  endextra[j]=c*end*z.A*sq(z.b)*z.P*factor/(1+sq(z.b));
  best[j]=total+W[j]*endextra[j];
 }
 for(int i=0;i<panels;i++){
  // Panels have endpoints end*(i/panels)^2; t times dt integrated exactly.
  I left=sq(I(i)/panels),right=sq(I(i+1)/panels);
  I u=end*I(left.l,right.h),t=z.A*u;
  I cap=(1+z.d*t)*negexp(z.d*t)/(1-u*z.a*z.ell);
  if(mode==1||mode==3)cap=exp_cap(u*(1-extra),cap);
  I gauss=t*(-1*z.sigma+t/2)+minval(.5,t*z.R);
  I k=t*z.A*pos(1-u)/(2*sq(1+z.peak2*t)),ang=k*pos(z.q-minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H))));
  I base=(1+z.d*t)*negexp(z.d*t), un=1-u*z.a*z.ell;
  base=minval(base,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  cap=minval(cap,base/un*negexp(ang));
  I flo=negexp((I(8)/9)*z.lg*sq(u));
  cap=minval(cap, flo*exp_cap(u*z.a*z.ell,2)*negexp(ang));
  I kw=t*z.A*pos(1-u)/(2*sq(1+z.dweighted*t));
  I allcharge=kw*z.q, single=z.A*t*pos(1-u)*z.ecap/(2*sq(un));
  ang=maxval(ang,pos(allcharge-single));
  base=minval(base,lup(z,t));cap=minval(cap,base/un*negexp(ang));
  I upper=exp_cap(gauss,cap);
  I den=1+z.peak*t;
  I g=pos(t*(1-u)*z.sigma/sq(den));
  I err=maxval(1-negexp(g),g/(1+g));
  I V=minval(1,z.be+sq(z.a*(1-u))*m2hi(z,t));
  I Vlo=z.be+sq(z.a*(1-u))*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I gplus=g+logDamping(z,t,u,den);
  I loss=maxval(vt*(1-negexp(allcharge)),maxval(z.pair/den,pos(Vlo-vlarge))*(1-negexp(gplus)));
  loss=maxval(loss,(z.be+sq(z.a*(1-u)*z.d)/den)*(1-negexp(ang)));
  I qm=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  loss=maxval(loss,couple(Vlo,up,vlarge,allcharge,qm));
  I singleupper=upper;
  upper=minval(upper,base*pos(V-loss));
  upper=minval(upper,flo*exp_cap(u*z.a*z.ell,2)*pos(1-z.pair*err));
  for(int j=0;j<nc;j++){
    if(best[j].h>=1.)continue;
    I c=cc[j];
    if(j==0){best[j]=best[j]+sq(scaled)*(sq(right)-sq(left))/2*upper;continue;}
    I den=t*(1-c*u0)+c*z.a;
    I Wr=(t*V+c*z.a*W[j])/den;
    I Wd=(t*Vlo+c*z.a)/den;
    I area=scaled*(right-left)*root(sq(t-c));
    I tl=scaled*left-c,tr=scaled*right-c;
    area=minval(area,(tr*root(sq(tr))-tl*root(sq(tl)))/2);
    I extra=W[j]-1, Wmin=1/(1-c*z.ell/z.H);
    I weighted=minval(upper+extra*singleupper,base*pos(Wr-Wmin*loss));
    // Convex deletion with the full W_c(t) weight.
    I maxel=velig/(1-c*minval(z.R,1/z.H+z.a*z.peak2));
    I maxall=vlarge/(1-c*z.R);
    I chargeplus=maxval(pos(Wd-maxel)*(1-negexp(allcharge)),pos(Wd-maxall)*(1-negexp(gplus)));
    chargeplus=maxval(chargeplus,couple(Wd,maxel,maxall,allcharge,qm));
    weighted=minval(weighted,base*pos(Wr-chargeplus));
    best[j]=best[j]+area*weighted;
  }
 }
 double ans=1e40;for(int j=0;j<nc;j++)ans=min(ans,best[j].h);return ans;
}
static double physcenter(const Data& z,I end,I mean,int mode,double center=0,I meanlo=0){
 // mode=0 whole segment; 1 small centroid (mean is cutoff); 2 shifted.
 I extra=0, endP;
 if(mode==1||mode==3){
  I V=sq(z.a*z.d)/z.be,d=1-z.ell,R=1+V/d,weight=V/(sq(d)+V);
  I inv=weight/sq(z.ell)+(1-weight)/sq(R);
  I eps=pos(maxval(1+sq(z.a)*(1-2*mean)-inv,
    sq(z.a)*(1-2*mean-(1+z.a)*(3+z.a)*sq(z.d)/z.be)));
  if(eps.l>1)return -1;
  extra=pos(maxval(1-root(pos(1-z.ell*eps)),1-root(pos((1-eps)/z.be))))/sq(z.b);
 }
 I scaled=z.A*end;
 I endcap=(1+z.d*scaled)*negexp(z.d*scaled);
 endP=exp_cap(-1*z.sigma*scaled+sq(scaled)/2,endcap);
 if(mode<2)endP=minval(endP,z.P);
 if(mode==1||mode==3)endP=minval(endP,negexp(end*extra));
 I endang=scaled*z.A*pos(1-end)*z.q/(2*sq(1+z.peak2*scaled));
 endP=minval(endP,endcap*negexp(endang+overcharge(z,scaled)));
 endP=minval(endP,negexp((I(8)/9)*z.lg*sq(end)+endang));
 if(mode<2)endP=minval(endP,negexp((I(8)/9)*z.lg));
 I factor=1;
 if(mode==3 && end.l<1){
    I dx=(1-end)*z.a, Z=z.a*(meanlo*(1+sq(z.b))-sq(z.b));
    I exponent=dx*(dx/2-Z)/sq(z.b);
    if(exponent.h>=8)return 100;
    factor=exp_cap(exponent,3500);
 }
 I total=endP+end*z.pr*factor*minval(1,root(pos(2*externalX/z.a)))/(1+sq(z.b));
 const int nc=7;
 double cs[nc]={0,.25,.5,.75,1,1.25,1.5};
 I cc[nc],W[nc],best[nc],endextra[nc];
 I u0=1/z.H,var=sq(z.a*z.d*z.b);
 I g=I((z.R-u0).h);
 for(int j=0;j<nc;j++){
  cc[j]=cs[j];
  if(cs[j]*z.R.h>=.96){W[j]=1e20;best[j]=1e20;continue;}
  I c=cc[j];
  W[j]=1+c*z.m3/(1-c*z.R);
  if(g.l>1e-9){
     I f=var/g,rlo=u0-f,rhi=u0+g;
     if((1-c*rhi).l>.02){
       I m3=u0*(1+2*sq(z.a*z.d))+(g-f)*sq(z.a*z.d);
       W[j]=minval(W[j],1+c*(m3-c*rlo*rhi)/((1-c*rlo)*(1-c*rhi)));
     }
  }
  endextra[j]=c*end*z.A*sq(z.b)*z.P*factor/(1+sq(z.b));
  best[j]=total+W[j]*endextra[j];
 }
 for(int i=0;i<panels+8;i++){
  // Panels have endpoints end*(i/panels)^2; t times dt integrated exactly.
  I left,right;
  if(i<panels){left=scaled.l*sq(I(i)/panels);right=scaled.l*sq(I(i+1)/panels);}
  else {I span=I(scaled.h)-scaled.l;left=scaled.l+span*(I(i-panels)/8);right=scaled.l+span*(I(i-panels+1)/8);}
  I t(left.l,right.h),u=meet(t/z.A,I(0,end.h));
  I cap=(1+z.d*t)*negexp(z.d*t)/(1-u*z.a*z.ell);
  if(mode==1||mode==3)cap=exp_cap(u*(1-extra),cap);
  I gauss=t*(-1*z.sigma+t/2)+minval(.5,t*z.R);
  I k=t*z.A*pos(1-u)/(2*sq(1+z.peak2*t)),ang=k*pos(z.q-minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H))));
  I base=(1+z.d*t)*negexp(z.d*t), un=1-u*z.a*z.ell;
  base=minval(base,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  cap=minval(cap,base/un*negexp(ang));
  I flo=negexp((I(8)/9)*z.lg*sq(u));
  cap=minval(cap, flo*exp_cap(u*z.a*z.ell,2)*negexp(ang));
  I kw=t*z.A*pos(1-u)/(2*sq(1+z.dweighted*t));
  I allcharge=kw*z.q, single=z.A*t*pos(1-u)*z.ecap/(2*sq(un));
  ang=maxval(ang,pos(allcharge-single));
  base=minval(base,lup(z,t));cap=minval(cap,base/un*negexp(ang));
  I upper=exp_cap(gauss,cap);
  I den=1+z.peak*t;
  I g=pos(t*(1-u)*z.sigma/sq(den));
  I err=maxval(1-negexp(g),g/(1+g));
  I V=minval(1,z.be+sq(z.a*(1-u))*m2hi(z,t));
  I Vlo=z.be+sq(z.a*(1-u))*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I gplus=g+logDamping(z,t,u,den);
  I loss=maxval(vt*(1-negexp(allcharge)),maxval(z.pair/den,pos(Vlo-vlarge))*(1-negexp(gplus)));
  loss=maxval(loss,(z.be+sq(z.a*(1-u)*z.d)/den)*(1-negexp(ang)));
  I qm=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  loss=maxval(loss,couple(Vlo,up,vlarge,allcharge,qm));
  I singleupper=upper;
  upper=minval(upper,base*pos(V-loss));
  upper=minval(upper,flo*exp_cap(u*z.a*z.ell,2)*pos(1-z.pair*err));
  for(int j=0;j<nc;j++){
    if(best[j].h>=1.)continue;
    I c=cc[j];
    if(j==0){best[j]=best[j]+(sq(right)-sq(left))/2*upper;continue;}
    I den=t*(1-c*u0)+c*z.a;
    I Wr=(t*V+c*z.a*W[j])/den;
    I Wd=(t*Vlo+c*z.a)/den;
    I area=(right-left)*root(sq(t-c));
    I tl=left-c,tr=right-c;
    area=minval(area,(tr*root(sq(tr))-tl*root(sq(tl)))/2);
    I extra=W[j]-1, Wmin=1/(1-c*z.ell/z.H);
    I weighted=minval(upper+extra*singleupper,base*pos(Wr-Wmin*loss));
    // Convex deletion with the full W_c(t) weight.
    I maxel=velig/(1-c*minval(z.R,1/z.H+z.a*z.peak2));
    I maxall=vlarge/(1-c*z.R);
    I chargeplus=maxval(pos(Wd-maxel)*(1-negexp(allcharge)),pos(Wd-maxall)*(1-negexp(gplus)));
    chargeplus=maxval(chargeplus,couple(Wd,maxel,maxall,allcharge,qm));
    weighted=minval(weighted,base*pos(Wr-chargeplus));
    best[j]=best[j]+area*weighted;
  }
 }
 double ans=1e40;for(int j=0;j<nc;j++)ans=min(ans,best[j].h);return ans;
}
static I signedcost(const Data& z){
 const I N=1/sq(z.b),g=z.peak,scale=N/(N+1),a=z.a*scale;
 I finite=negexp(I(8)/9*z.lg);
 I weight=minval(negexp(logDamping(z,z.A,1,1+g*z.A)),negexp(overcharge(z,z.A)));
 I factor=a-1+weight;
 I prior=I(minval(z.P,finite).h)*a;
 if(factor.h>=0)prior=minval(prior,factor*z.P);
 else prior=minval(prior,factor*ldown(z,z.A));
 return prior;
}
static double gap(const Data& z){
 I total=0;
 for(int i=0;i<panels;i++){
  I left=sq(I(i)/panels),right=sq(I(i+1)/panels);
  I u(left.l,right.h),t=z.A*u,one=pos(1-u),un=1-u*z.a*z.ell;
  I Llo=negexp(sq(z.d*t)/(2*un));
  I Lup=(1+z.d*t)*negexp(z.d*t);
  Lup=minval(Lup,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  I den=1+z.peak*t;
  I Vlo=z.be+sq(z.a*one)*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I k=pos(t*z.A*one/(2*sq(1+z.peak2*t)));
  I kw=pos(t*z.A*one/(2*sq(1+z.dweighted*t)));
  I allcharge=kw*z.q,single=t*z.A*one*z.ecap/(2*sq(un));
  I angular1=vt*(1-negexp(allcharge));
  I cm=minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H)));
  angular1=maxval(angular1,(z.be+sq(z.a*one*z.d)/den)*(1-negexp(k*pos(z.q-cm))));
  angular1=maxval(angular1,Vlo*(1-negexp(pos(allcharge-single))));
  I ov=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  angular1=maxval(angular1,couple(Vlo,up,vlarge,allcharge,ov));
  I gainper=vt*kw/(1+allcharge);

  I g=pos(t*one*z.sigma/sq(den));
  I gplus=g+logDamping(z,t,u,den);
  I angular2=maxval(z.pair/den,pos(Vlo-vlarge))*maxval(1-negexp(gplus),gplus/(1+gplus));
  I remainder=maxval(angular1,angular2)-z.q/un+z.neg/den;
  for(double y: {0.,.125,.25,.5})remainder=maxval(remainder,z.q*((1-y)*gainper-1/un)+y*angular2+z.neg/den);
  remainder=maxval(remainder,maxval(angular1,angular2)-z.be+(1-sq(z.a*one))*m2lo(z,t));
  Llo=maxval(Llo,ldown(z,t));Lup=minval(Lup,lup(z,t));
  double gl=(remainder*I(Llo.l,Lup.h)).l;
  total=total+sq(z.A)*(sq(right)-sq(left))/2*I(gl);
 }
 return (total-signedcost(z)).l;
}

static double fixedgap(const Data& z){
 I total=0;
 for(int i=0;i<=panels;i++){
  I left,right;
  if(i==panels){left=z.A.l;right=z.A.h;}
  else {left=z.A.l*sq(I(i)/panels);right=z.A.l*sq(I(i+1)/panels);}
  I t(left.l,right.h),u=meet(t/z.A,I(0,1)),one=pos(1-u),un=1-u*z.a*z.ell;
  I Llo=negexp(sq(z.d*t)/(2*un));
  I Lup=(1+z.d*t)*negexp(z.d*t);
  Lup=minval(Lup,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  I den=1+z.peak*t;
  I Vlo=z.be+sq(z.a*one)*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I k=pos(t*z.A*one/(2*sq(1+z.peak2*t)));
  I kw=pos(t*z.A*one/(2*sq(1+z.dweighted*t)));
  I allcharge=kw*z.q,single=t*z.A*one*z.ecap/(2*sq(un));
  I angular1=vt*(1-negexp(allcharge));
  I cm=minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H)));
  angular1=maxval(angular1,(z.be+sq(z.a*one*z.d)/den)*(1-negexp(k*pos(z.q-cm))));
  angular1=maxval(angular1,Vlo*(1-negexp(pos(allcharge-single))));
  I ov=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  angular1=maxval(angular1,couple(Vlo,up,vlarge,allcharge,ov));
  I gainper=vt*kw/(1+allcharge);

  I g=pos(t*one*z.sigma/sq(den));
  I gplus=g+logDamping(z,t,u,den);
  I angular2=maxval(z.pair/den,pos(Vlo-vlarge))*maxval(1-negexp(gplus),gplus/(1+gplus));
  I remainder=maxval(angular1,angular2)-z.q/un+z.neg/den;
  for(double y: {0.,.125,.25,.5})remainder=maxval(remainder,z.q*((1-y)*gainper-1/un)+y*angular2+z.neg/den);
  remainder=maxval(remainder,maxval(angular1,angular2)-z.be+(1-sq(z.a*one))*m2lo(z,t));
  Llo=maxval(Llo,ldown(z,t));Lup=minval(Lup,lup(z,t));
  double gl=(remainder*I(Llo.l,Lup.h)).l;
  total=total+(sq(right)-sq(left))/2*I(i==panels?min(0.,gl):gl);
 }
 return (total-signedcost(z)).l;
}

static double gapQ(const Data& z){
 I total[2]={0,0};
 for(int i=0;i<=panels;i++){
  I left,right;
  if(i==panels){left=z.A.l;right=z.A.h;}
  else {left=z.A.l*sq(I(i)/panels);right=z.A.l*sq(I(i+1)/panels);}
  I t(left.l,right.h),u=meet(t/z.A,I(0,1)),one=pos(1-u),un=1-u*z.a*z.ell;
  I Llo=negexp(sq(z.d*t)/(2*un));
  I Lup=(1+z.d*t)*negexp(z.d*t);
  Lup=minval(Lup,negexp(sq(z.d*t)/(2*(1+I(2)/3*z.peak*t))));
  I den=1+z.peak*t;
  I Vlo=z.be+sq(z.a*one)*m2lo(z,t);
  I vlarge=sq(1/z.H+z.a*z.peak)/den;
  I velig=sq(1/z.H+z.a*z.peak2)/(1+z.peak2*t);
  I vt=pos(Vlo-minval(sq(z.cost)/un,velig));
  I k=pos(t*z.A*one/(2*sq(1+z.peak2*t)));
  I kw=pos(t*z.A*one/(2*sq(1+z.dweighted*t)));
  I allcharge=kw*z.q,single=t*z.A*one*z.ecap/(2*sq(un));
  I angular1=vt*(1-negexp(allcharge));
  I cm=minval(sq(z.cost),1/((1-sq(z.a))*sq(z.H)));
  angular1=maxval(angular1,(z.be+sq(z.a*one*z.d)/den)*(1-negexp(k*pos(z.q-cm))));
  angular1=maxval(angular1,Vlo*(1-negexp(pos(allcharge-single))));
  I ov=overcharge(z,t),up=minval(sq(z.cost)/un,velig);
  angular1=maxval(angular1,couple(Vlo,up,vlarge,allcharge,ov));
  I gainper=vt*kw/(1+allcharge);

  I g=pos(t*one*z.sigma/sq(den));
  I gplus=g+logDamping(z,t,u,den);
  I angular2=maxval(z.pair/den,pos(Vlo-vlarge))*maxval(1-negexp(gplus),gplus/(1+gplus));
  Llo=maxval(Llo,ldown(z,t));Lup=minval(Lup,lup(z,t));
  I both=couple(Vlo,up,vlarge,allcharge,ov);
  const I qr[]={z.q.l,z.q.h};
  I weight=1/un-1/den;
  I cst=(sq(z.d)-1)/den, direct=-1*z.be+(1-sq(z.a*one))*m2lo(z,t);
  I Vang=maxval(z.pair/den,pos(Vlo-vlarge));
  double best=-1e50;I chosen[2]={I(-1e30),I(-1e30)};
  for(int mode=0;mode<10;mode++){
   I y[2]; if(mode/2==3 && (kw*qr[0]-single).l<=0) continue;
   for(int e=0;e<2;e++){
     I x=qr[e],loss;
     if(mode/2==0)loss=vt*(1-negexp(kw*x));
     else if(mode/2==1)loss=angular2;
     else if(mode/2==2)loss=Vang*(1-negexp(t*one*z.A*x/(2*sq(den))+logDamping(z,t,u,den)));
     else if(mode/2==3)loss=Vlo*(1-negexp(kw*x-single));
     else loss=both;
     I re=loss+(mode%2==0?cst-weight*x:direct);
     y[e]=I((re*I(Llo.l,Lup.h)).l);
   }
   // Select one concave lower function for the whole Q interval.
   double score=.5*y[0].l+.5*y[1].l;
   if(score>best){best=score;chosen[0]=y[0];chosen[1]=y[1];}
  }
  for(int e=0;e<2;e++)total[e]=total[e]+(sq(right)-sq(left))/2*I(i==panels?min(0.,chosen[e].l):chosen[e].l);
 }
 return (minval(total[0],total[1])-signedcost(z)).l;
}

// Exact scalar logarithm enclosure via positive atanh series on [1,2].
static I rat(I x,I c){return sq(1+x)/(1+c*sq(x));}
static I dualenv(const Data& z,I u,bool deleted){
 I N=1/sq(z.b), h=1-sq(z.a), ell=z.ell, c=h*u,w=u/h;
 I rmax=minval(z.a*N*ell,1+z.A*z.peak),r0=1/(1-z.a);
 I g=minval(sq(1+ell)/(1+c),rat(rmax,c));
 I gt=maxval(g,minval(rat(r0,c),rat(rmax,c)));
 I c1=c/(1+c);
 I kl=pos(c1*(1-c*g/2)),kt=minval(kl,pos(c1*(1-c*gt/2)));
 // kl >= Taylor remainder on all r, kt on the tail r>=r0.
 // A common upper on the variance cost avoids interval dependency.
 I kern=minval(kl*sq(z.d),kl*pos(sq(z.d)-z.neg)+kt*z.neg);
 I upper=1e20;
 for(double k:{.75,1.,1.125,1.25,1.5,1.75,2.,2.5,3.}){
   I lam=k*w,lp=1+lam;
   I x=u*(sq(z.a)/h+h+sq(z.a)*u-k/h)/lp; // U(1)(1+c)/(1+lam)-1
   I logratio=x-sq(x)/(2*(1+pos(x)));
   if(x.l>-.98)logratio=minval(logratio,logint(1+x));
   I f=(lp*logratio+lam*logint(I(k)))/2;
   I charge=lp*sq(z.A)*kern/2-lam*z.lg;
   if(deleted){
      I slope=lp*c1;
      I bmax=slope*(1+z.a/h)-lam+lam*logint(k*(1+c)/(h*lp));
      charge=charge+bmax;
   }
   I expo=(N-(deleted?1:0))*f+charge;
   upper=minval(upper,exp_cap(expo,upper));
 }
 return upper;
}
static double dualtest(const Data& z){
 I cost=minval(z.P,dualenv(z,1,false))+z.pr;
 for(int j=0;j<panels;j++){
  I l=sq(I(j)/panels),r=sq(I(j+1)/panels),u(l.l,r.h),t=u*z.A,un=1-u*z.a*z.ell;
  I base=(1+z.d*t)*negexp(z.d*t);
  I env=exp_cap(t*(-1*z.sigma+t/2)+minval(.5,t*z.R),base/un);
  I best=dualenv(z,u,true);
  cost=cost+sq(z.A)*(sq(r)-sq(l))/2*minval(best,env);
  if(cost.l>1.01)return 2;
 }
 return cost.h;
}
static bool mcent(const Data& z){
 I var=sq(z.a*z.d)/z.be,cap=z.peak*z.A;
 I rweighted=1+cap;
 if(cap.l>0)rweighted=maxval(z.ell,1+cap-var/cap);
 I glob=var*(1+rweighted)/sq(rweighted);
 I cmax=1-(glob+sq(z.A)*z.q*sq(z.b)/(2*sq(1+z.A*z.dweighted)))/sq(z.a);
 const double edges[]={-16.,-1.0,-.75,-.50,-.25,0,.125,.25,.375,.5,.75,1.,16.};
 for(int j=0;j<12;j++){
  bool ok=false; I low=edges[j],high=minval(edges[j+1],cmax);
  if(high.h<low.l||(high*z.a).h<-1||(low*z.a).l>1)continue;
  for(double e:{1.,.875,.75,.625,.5,.375,.25}){
   for(double c:{0.,.5,.25,.75}){
    if(first(z,e,high,3,c,low)<1){ok=true;break;}
   }
   if(ok)break;
  }
  if(!ok)return false;
 }
 return true;
}
static std::array<long long,5> modes{};
static bool lockpeak(Data& z,I g){
 I h=1-sq(z.a),N=1/sq(z.b),A=z.A,H=z.H;
 g=meet(g,I(max({0.,(sq(z.d)*H*sq(z.b)/z.ell).l,((I(externalPeak.l)-1/H)/z.a).l}),z.peak.h));
 if(g.l>g.h||(sq(z.d)-(1+1/(N-1))*sq(g)).h<0)return false;
 I r=1+A*g,neg0=pos(h*sq(g)-2*z.a*g/H-1/sq(H));if((z.neg-neg0).h<0)return false;
 I rest2=pos(sq(z.d)-sq(g)),gr=minval(g,root(rest2));
 gr=minval(gr,(z.a/H+root(1/sq(H)+h*pos(z.neg-neg0)))/h);
 z.locked=true;z.gt=I(g.l);z.gs=I(root(rest2).l);
 z.peak=I(g.h);z.R=minval(z.R,1/H+z.a*z.peak);
 z.peak2=minval(z.peak2,z.peak);
 if((g-z.cost).l>0)z.peak2=minval(z.peak2,gr);
 z.dweighted=minval(z.dweighted,z.peak2);
 I p=pos((r-z.ell)/(N*(1-z.ell))),r0=1/(1-z.a),mu=z.a*z.q/(z.be*(1-z.a));
 if(p.l>=1)return false;
 if(mu.l>0){
  I ref=r0-mu-p.l*sq(pos(mu-pos(r0-r)))/((1-I(p.l))*mu);
  z.dweighted=minval(z.dweighted,pos(ref-1)/A);
 }
 z.pair=maxval(z.pair,pos(1-sq(z.R)));
 z.m3=minval(z.m3,(1+2*sq(z.a*z.d))/H+z.a*sq(z.a)*thirdmax(z));
 z.P=minval(z.P,lup(z,A));z.pr=z.a*z.P;
 return true;
}
static int check(Box b){
 Data z(b);if(z.empty)return 1;
 I sig=externalX/(sq(z.b)*z.H);
 if(z.sigma.l>sig.h)return 1;
 z.sigma=maxval(z.sigma,I(sig.l));
 z.P=minval(z.P,externalProduct);
 refine(z);if(z.empty)return 1;
 I N=1/sq(z.b), h=1-sq(z.a);
 if((z.sigma-N/z.H).l>0)return 1;
 if(z.d.l>=1.80 && z.a.h<.80 && N.l>=60)return 1;
 I loga=z.a-sq(z.a)/2+z.a*sq(z.a)/3;
 if((negexp(loga*N)*(1+N)*(1+N*z.a*(1-z.a)/2)-z.P).l>0)return 1;
 
 if(allcenter(z,1,0,0)<1)return 2;
 if(gapQ(z)>0)return 4;
 if(physcenter(z,1,0,0)<1)return 2;
 if(fixedgap(z)>0)return 4;
 bool alle=true;const double fr[]={0,.5,.72,.87,1};
 for(int i=0;i<4;i++){
  Data w=z;if(!lockpeak(w,I(lo(fr[i]*z.peak.h),hi(fr[i+1]*z.peak.h))))continue;
  if(allcenter(w,1,0,0)<1 || gapQ(w)>0 || physcenter(w,1,0,0)<1)continue;
  alle=false;break;
 }
 if(alle)return 2;
 return 0;
}
static int nodeLimit=650;static double startScale[4];static int maxDepth=36;static long long nodes=0,fails=0;
static void run(Box box,int depth){
 if(fails)return;
 I di=1/sq(box.b);double nlo=std::ceil(di.l),nhi=std::floor(di.h);if(nlo>nhi){modes[1]++;return;}
 box.b=meet(box.b,1/root(I(nlo,nhi)));
 nodes++;if(nodes>nodeLimit){++fails;return;}int c=check(box);if(c){modes[c]++;return;}
 if(depth>=maxDepth){
  ++fails;if(false)std::printf("OPEN a=%.8g..%.8g b=%.8g..%.8g d=%.8g..%.8g q=%.8g..%.8g\n",box.a.l,box.a.h,box.b.l,box.b.h,box.d.l,box.d.h,box.q.l,box.q.h);return;}
 I *x[]={&box.a,&box.b,&box.d,&box.q};
 int dim=0;double mx=-1;
 for(int i=0;i<4;i++){double t=(x[i]->h-x[i]->l)*startScale[i];if(t>mx){mx=t;dim=i;}}
 I old=*x[dim];double mid=(old.l+old.h)/2;x[dim]->h=mid;run(box,depth+1);*x[dim]=I(mid,old.h);run(box,depth+1);
}
static int supplied_cli(int argc,char**argv){
 if(argc<7)return 2;int k=atoi(argv[1]),j=atoi(argv[2]),qbin=atoi(argv[3]);panels=atoi(argv[4]);maxDepth=atoi(argv[5]);int bbin=atoi(argv[6]);
 // raw dyadics a=k/64,b=l/1024,d=j/16,Q=m/4
 startScale[0]=9;startScale[1]=35;startScale[2]=2.4;startScale[3]=1;
 if(argc>11)nodeLimit=atoi(argv[11]);if(argc>15)for(int i=0;i<4;i++)startScale[i]=atof(argv[12+i]);init_exp();Box box{I(k/64.,(k+1)/64.),I(bbin/1024.,(bbin+1)/1024.),I(j/16.,(j+1)/16.),I(qbin/4.,(qbin+1)/4.)};
 if(argc>7){ // Entire b and Q ranges; domain of the selected parameter slab.
   box.a=meet(box.a,I(argc>9?dec(atof(argv[9])).l:dec(.1).l,argc>10?dec(atof(argv[10])).h:.5));
   box.d=meet(box.d,I(0,dec(1.90).h));
   box.b=I(argc>8?dec(atof(argv[8])).l:3/1024.,dec(atof(argv[7])).h);
   box.q=I(0,1);
   if(box.a.l>box.a.h || box.d.l>box.d.h) return 2;
 }
 run(box,0);std::printf("k=%d j=%d q=%d b=%d nodes=%lld leaves=%lld/%lld/%lld/%lld open=%lld\n",k,j,qbin,bbin,nodes,modes[1],modes[2],modes[3],modes[4],fails);return fails?1:0;
}

extern "C" __declspec(dllexport) int tz_middle(int Nlo,int Nhi,double al,double ah,
        double yl,double yh,double xl,double xh,double qlo,double qhi,double prod,double mlo,double mhi,
        int timePanels,int depth,int budget,double* result){
    try{
        static bool ready=false;if(!ready){init_exp();ready=true;}
        if(Nlo<5||Nhi<Nlo||al<.20||ah>=.99999||yl<1.||yh<yl)return 0;
        externalX=I(xl,xh);externalBe=1/I(yl,yh);externalProduct=I(std::min(1.,prod));externalPeak=I(mlo,mhi);
        I a(al,ah),d=root(pos(1-externalBe))/a,b=1/root(I(Nlo,Nhi));
        I q=meet(I(qlo,qhi),I(max(0.,(1-sq(d)).l),min(1.,(2*externalX*externalBe/a).h)));
        if(q.l>q.h){result[0]=0;return 1;}
        panels=timePanels;maxDepth=depth;nodeLimit=budget;nodes=0;fails=0;modes.fill(0);
        startScale[0]=9.;startScale[1]=35.;startScale[2]=2.4;startScale[3]=1.;
        run(Box{a,b,d,q},0);
        result[0]=static_cast<double>(nodes);
        return fails?0:1;
    }catch(...){result[0]=-1;return -1;}
}
