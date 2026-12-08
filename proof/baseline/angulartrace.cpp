#include "angular_arithmetic.hpp"
#include <vector>
struct Box {I a,y,m,b;}; // b=1/sqrt(N)
static I suppliedX,suppliedQ;static double entropyFloor=0.;
struct Stat {
 Box b; I N,H,A,D,C,MoverH,E,ell,mumin,sub,mu,sqrt1y,h;
 int cert=0;
 Stat(Box bb):b(bb){
  N=1/sq(b.b);h=pos(1-sq(b.a));ell=1/(1+b.a);
  if(b.y.h<=0||b.y.l>=1){cert=1;return;}
  b.y=meet(b.y,I((1/(ell+N*sq(b.a*ell))).l,1));
  if(b.y.l>b.y.h){cert=1;return;}
  H=root(N/b.y);A=b.a*H;I av=1-b.a*suppliedX/2;
  // M/h = log(1+x)/x * N(1-a/2), a regular function at h=0.
  I x=N*h*av;
  auto rat=[](double m){if(m<=1e-7)return I(lo(1-m/2),hi(1.));return logpt(1+m)/m;};
  MoverH=N*av*I(rat(max(0.,x.h)).l,rat(max(0.,x.l)).h);
  E=I(entropyFloor);
  // E <= .774 * (H^2-N) since all r >= 1/2 and phi(t)/t^2 decreases.
  if((dec(.774)*N*(1-b.y)/b.y-E).h<0){cert=1;return;}
  b.y=meet(b.y,I(0,(1/(1+E/(dec(.774)*N))).h));
  if(b.y.l>b.y.h){cert=1;return;}
  H=root(N/b.y);A=b.a*H;sqrt1y=root(1-b.y);D=sqrt1y/b.a;C=H*sqrt1y;
  mumin=ell/H;I mlo=maxval(1/root(N),(1/b.y-ell)/((1-ell)*H));
  I reserve=(1+b.a/2)/(sq(1+b.a)*(1-b.a/2));
  I mhi=minval(root(pos(1-(N-1)*sq(mumin))),minval(1/H+sqrt1y,(N*b.a*ell+ell-reserve)/H));
  b.m=meet(b.m,I(mlo.l,mhi.h));if(b.m.l>b.m.h){cert=1;return;}
  sub=minval(b.m,root(pos(1-sq(b.m)-(N-2)*sq(mumin))));
  if(sub.h<mumin.l){cert=1;return;}
  I X=N-b.m*H-(N-1)*ell;
  I V=(1-sq(b.m))*sq(H);
  I X2=V-(N-1)*sq(ell)-2*ell*X;
  if(X.h<0 || X2.h<0 || (X2-sq(X)).l>0 || ((N-1)*X2-sq(X)).h<0){cert=1;return;}
  sub=minval(sub,(ell+minval(pos(X),root(pos(X2))))/H);
  
  I R=b.m*H,val=pos(R-1);
  // For maximum r=R >=1, exact phi(R-1); use monotonicity without cancellation.
  I phi=maxval(0,val-logint(1+val));
  I rest=pos((1-sq(b.m))*sq(H)-N+2*R-1);
  I restcap=pos(sub*H-1);
  I psi=I(1)/8/(1+restcap/3)+I(3)/8/(1+I(7)/9*restcap);
  E=maxval(E,phi+rest*psi);
  mu=maxval(maxval(A*suppliedQ/2,N*suppliedX/H),maxval(0,A*(1-sq(D))/2+MoverH/A));
 }
};
static int panels=64, partitions=12;
static bool drift(const Stat& z,double s){
 // Full first integration by parts; integration beyond A only increases the upper bound.
 I E=z.E,D=z.D,H=z.H,A=z.A, a=z.b.a,m=z.b.m;
 I Z=cap1((m-1/H)/z.sqrt1y);
 if(Z.l>Z.h)return true;
 I om=pos(1-sq(m)), c=root(pos(1-sq(Z)));
 I tot=a*negexp(E)+minval(negexp(E),negexp((I(8)/9)*z.h*z.MoverH));int nb=max(60,panels);double T=min(18.,A.h);
 for(int j=0;j<nb;j++){
  I tl=I(T)*j/nb,tr=I(T)*(j+1)/nb,t(tl.l,tr.h),x=D*t;
  I ga1=t*(-s+m+om*t/2),ga2=t*(I(-s)+t/2)+minval(.5,t*z.sub);
  I r1=exp_cap(ga1,1/sq(m)),r2=exp_cap(ga2,1e12);
  // Do not cap individual term to 1: exp_cap caps allocations only after addition.
  // min(exp(g1)*m², 1) + min(exp(g2)*(1-m²),1) dominates min(1, the true sum).
  I gs=sq(m)*r1+om*r2;
  I rad=(1+Z*x)*(1+c*x)*negexp((Z+c)*x);
  I u=cap1(t/A);
  I ent=negexp(E*sq(u)/(1+a*(1-u)));
  I val=minval(1,minval(gs,minval(rad,ent)));
  tot=tot+(sq(tr)-sq(tl))/2*val;
  if(tot.l>=1)return false;
 }
 if(A.h>T){
  I t=T,x=t*D;
  I rad=(1+Z*x)*(1+c*x)*negexp((Z+c)*x);
  I slope=sq(D)*T/(1+Z*x);
  I tail=rad*(T/slope+1/sq(slope));
  I u=cap1(t/A),de=1+a*(1-u);
  tail=minval(tail,sq(A)*de/(2*E)*negexp(E*sq(u)/de));
  tot=tot+tail;
 }
 return tot.h<1;
}
struct Local {I low,up,g0,g1,m,k[4]; bool ok=true;};
static constexpr double weights[]={0,.25,.5,.7};
static Local each(const Stat& z,I m,I sig,int npm){
 Local o;o.m=m;I H=z.H,A=z.A,D=z.D,C=z.C,a=z.b.a,N=z.N,y=z.b.y;
 I Z=meet((m-1/H)/z.sqrt1y,I(-1,1));
 if(Z.l>Z.h){o.ok=false;return o;}
 I Zsq=sq(Z),W=pos(1-sq(m)),zz=pos(1-Zsq);
 I rem=minval(z.b.m,root(pos(1-sq(m)-(N-2)*sq(z.mumin))));
 I B=maxval(0,minval(root(zz),(rem-1/H)/z.sqrt1y)); // upper bound for every remaining normalized d_i
 I bb=z.ell/(D*H), rr=pos((2*m/H-1/sq(H)-z.h*sq(m))/sq(a)); // largest signed-coefficient upper
 I cs=(2*m/H-1/sq(H)-z.h*sq(m))/sq(a);
 I alpha=cs.h<=0?I(0):2/A; // (v-d²) / gamma upper
 o.g0=maxval(0,maxval(A*cs/2,((1-a)*m-1/H)/a));
 if(m.l>.83 && (m*H).l>20){
  I k=m-dec(2.5)/H;
  I U=z.N/H-m, tiny=negexp(m*H-1);
  // Primitive remainder aP/n <= (R/n) exp(1-R) <= exp(1-R).
  for(int z0=0;z0<6;z0++){
   I err=W*(1/sq(k)+2*U/(k*sq(k)))+(1+U*H)*tiny;
   if(err.h>=1)break;
   I shift=sq(U)*(2*W/(sq(k)*k)+2*H*tiny)/(1-err);
   o.g0=maxval(o.g0,2*(m-1/H)/a-shift);
   U=minval(U,m+shift);
  }
 }
 if(o.g0.l>0)alpha=minval(alpha,pos(cs)/I(o.g0.l));
 o.g1=minval(sig,(m-1/H)/a+m);
 if(o.g0.l>o.g1.h || o.g1.h<0){o.ok=false;return o;}
 I sEff[4];
 for(int w=0;w<4;w++){
  double al=weights[w];
  if(al && o.g1.h>0)sEff[w]=sig/(1-al+al*sig*sq(m)/I(o.g1.h));
  else sEff[w]=sig/(1-al);
 }
 const double U=min(C.l,14.0);
 if(U<=0){o.ok=false;return o;}
 int np=max(32,npm);
 o.low=0;o.up=alpha;
 for(int ww=0;ww<4;ww++)o.k[ww]=0;
 for(int p=0;p<np;p++){
  I l=I(U)*p/np,r=I(U)*(p+1)/np,u(l.l,r.h);
  I measure=(sq(r)-sq(l))/2;
  I nu=bb*u,Llow=0;
  if(nu.h<.999999){
   I coeff=.5+nu/3+sq(nu)/(4*(1-nu));
   Llow=ee(-1*Z*u-zz*sq(u)*coeff);
  }
  // Lower bound on phi(Bu)/(Bu)^2 by Jensen on [0,1/2] and [1/2,1].
  I v=B*u,coef=I(1)/8/(1+v/3)+I(3)/8/(1+I(7)/9*v);
  I Lhi=ee(-1*Z*u-zz*sq(u)*coef);
  o.low=o.low+measure*Llow;
  I den=1+Z*u;
  I V=W*den/(1+B*u);
  V=maxval(V,y*den+(1-y)*sq(1-u/C)*(Zsq+den*zz/(1+B*u))-sq(m));
  I t=u/D;I ag=alpha;if(cs.h<0 && o.g1.h>0)ag=minval(ag,cs/I(o.g1.h));I f=t*pos(1-ag*t/2)/sq(den);
  // -log(1-2g f)/(2g) >= f + gf² +(4/3)g²f³ + 2g³f⁴.
  I vv=f*I(max(0.,o.g0.l));I F=f*(1+vv*(1+vv*(I(4)/3+vv*(2+vv*(I(16)/5+vv*(I(16)/3+vv*(I(64)/7+16*vv)))))));
  for(int ww=0;ww<4;ww++){
   I net=V*((1-negexp(sEff[ww]*F))/sEff[ww])-alpha;
   o.k[ww]=o.k[ww]+measure*I(net.l)*I(net.l>=0?Llow.l:Lhi.h);
  }
 }
 I t=U,v=B*t,coef=I(1)/8/(1+v/3)+I(3)/8/(1+I(7)/9*v);
 I Lhi=ee(-1*Z*t-zz*sq(t)*coef);
 I slope=Z+zz*t/(1+B*t), tail;
 if(slope.l>0)tail=Lhi*(t/slope+1/sq(slope));
 else tail=I(1e9);
 if(slope.l>=0)tail=minval(tail,Lhi*pos(sq(C)-sq(t))/2);
 for(int ww=0;ww<4;ww++)o.k[ww]=o.k[ww]-alpha*tail;
 return o;
}
static double joint(const Stat& z,const Local& main,const std::vector<Local>& rest,I J,I gr,I s,int ww,double th,bool exact){
 I m=z.b.m, N=z.N,H=z.H;
 I target=th*J*(exact? I(0):2/z.A);
 I k=main.k[ww]+th*J*main.up-target;
 I signedMain=(2*m/H-1/sq(H)-z.h*sq(m))/sq(z.b.a);
 I negative=maxval(pos(-1*signedMain),pos(sq(z.D)-1));
 I credit=(exact?th*J*(sq(z.D)-1):th*J*2*z.MoverH/sq(z.A))+(1-th)*J*negative;
 I cost=z.b.a*negexp(z.E)*sq(z.D);
 auto bound=[&](double kk){
   double g0=max(0.,main.g0.l),g1=main.g1.h,pivot=min(g1,max(g0,z.mu.l-gr.l));I L=1e30;
   for(double t:{g0,g1,pivot}){
     I vv=dec(t);I rem=kk<0?s-vv:maxval(I(gr.l),I(z.mu.l)-vv);
     L=minval(L,I(k.l)*vv+I(kk)*rem);
   }
   return L;
 };
 std::vector<I> kr;I krmin=1e30,krmax=-1e30;
 for(auto x:rest){I a=x.k[ww]+th*J*x.up-target;kr.push_back(I(a.l));krmin=minval(krmin,I(a.l));krmax=maxval(krmax,I(a.l));}
 I low=bound(krmin.l)+credit-cost;
 if(low.l>1e-12)return low.l;
 I W=pos(1-sq(m)),S=N/H-m-(N-1)*z.mumin;
 I R=pos(1-z.b.y-sq(m-1/H));I nr=N-1;
 for(int h=0;h<7;h++){
  std::vector<I> weights;
  for(auto x:rest){
   I p=sq(x.m)/W,un=1/nr;
   I ex=S.l>0?pos(x.m-z.mumin)/S:un;
   I rad=R.l>0?sq(x.m-1/H)/R:un;
   if(h==0)weights.push_back(p);
   if(h==1)weights.push_back(ex);
   if(h==2)weights.push_back(rad);
   if(h==3)weights.push_back(un);
   if(h==4)weights.push_back((p+ex)/2);
   if(h==5)weights.push_back((p+un)/2);
   if(h==6)weights.push_back((rad+ex)/2);
  }
  for(double blend:{.1,.25,.45,.65,.85,1.0}){
   double eta=(1-blend)*krmin.l+blend*krmax.h;
   I pen=1e30;bool good=true;
   for(size_t i=0;i<rest.size();i++){
    I kd=kr[i]-eta,term=kd*(kd.l>=0?I(rest[i].g0.l):I(rest[i].g1.h));
    I w=weights[i];
    if(w.l<=0){if(term.l<0){good=false;break;}pen=minval(pen,0);continue;}
    pen=minval(pen,term/w);
   }
   if(good)low=maxval(low,bound(eta)+pen+credit-cost);
   if(low.l>1e-12)return low.l;
  }
 }
 return low.l;
}
static long long hist[7],nodes,open;
static bool mobius(const Stat& z){
 I N=z.N,H=z.H,a=z.b.a,R=z.b.m*H,V=(1-sq(z.b.m))*sq(H);
 I L=maxval((R-1)/a,(N-1-z.h*V)/(2*a)),B=N-R;
 if(L.l>B.h)return true;
 I surplus=L-R;if(surplus.l<=0 || R.l<3)return false;
 I huge=R*L/surplus, r2=z.sub*H;
 I MA=maxval(1+a*R,a*huge-1);
 I d=negexp(R-1), val=MA*d+a*R*d*sq(B)/((N+1)*surplus);
 I rate1=L-r2,rate2=R+z.ell-2;
 int pp=48;
 for(int i=0;i<pp;i++){
  I l=a*sq(I(i)/pp),r=a*sq(I(i+1)/pp);
  I lm=l*rate1-V*sq(l)/2,rm=r*rate1-V*sq(r)/2;
  I decay=maxval(minval(lm,rm),rate2*l/a);
  I M=maxval(1+r*R,r*huge-1);
  val=val+V*(sq(r)-sq(l))/2*M*negexp(decay);
  if(val.l>1.01)return false;
 }
 return val.h<1;
}
static int check(Box b){
 Stat z(b);if(z.cert)return 1; if(mobius(z))return 2;
 I m=z.b.m;
 // The signed recurrence argument proved separately applies if this index is eligible.
 
 double cap=(z.N*suppliedX/z.H).h;
 double minS=max(0.,z.mu.l);
 if(minS>cap || drift(z,minS))return 2;
 double base=minS,hi=cap;
 for(int j=0;j<5;j++){double p=(base+hi)/2;if(drift(z,p))hi=p;else base=p;}
 I s=I(hi);
 I gr=maxval(0,((z.N+1)/2-m*z.H-z.h*sq(z.H)*(1-sq(m))/2)/(b.a*z.H));
 if(gr.l>s.h)return 2;
 Local main=each(z,m,s,panels);
 if(!main.ok)return 2;
 main.g1=minval(main.g1,pos(s-gr));if(main.g0.l>main.g1.h)return 2;
 std::vector<Local> rest;
 for(int i=0;i<partitions;i++){
   double l=z.mumin.l, r=z.sub.h;
   I add=I(r)-l;
   I msub(l+(add*i/partitions).l,l+(add*(i+1)/partitions).h);
   msub=I(lo(msub.l),::hi(msub.h));
   Local u=each(z,msub,s,panels);if(u.ok)rest.push_back(u);
 }
 if(rest.empty())return 2;
 I J=minval(main.low,rest[0].low);for(auto x:rest)J=minval(J,x.low);
 J=I(max(0.,J.l));
 for(int ww=0;ww<4;ww++)for(double th:{0.,.5,1.}){
  I k=main.k[ww]+th*J*(main.up-2/z.A);
  I kR=1e50;for(auto x:rest)kR=minval(kR,x.k[ww]+th*J*(x.up-2/z.A));
  double g0=max(0.,main.g0.l),g1=main.g1.h;
  double pivot=min(g1,max(g0,(z.mu-gr).l));
  // Lower bound common feasible polygon using gr.lo and mu.lo as its constraints.
  pivot=min(g1,max(g0,z.mu.l-gr.l));
  I L=1e30;
  for(double t:{g0,g1,pivot}){
   I zz=dec(t); I rem=kR.l<0?(s-zz):maxval(I(gr.l),I(z.mu.l)-zz);
   L=minval(L,I(k.l)*zz+I(kR.l)*rem);
  }
  I signedMain=(2*m/z.H-1/sq(z.H)-z.h*sq(m))/sq(b.a);
  I negative=maxval(pos(-1*signedMain),pos(sq(z.D)-1));
  I credit=th*J*2*z.MoverH/sq(z.A)+(1-th)*J*negative;
  if((L+credit-b.a*negexp(z.E)*sq(z.D)).l>1e-12)return 3;
  if(joint(z,main,rest,J,gr,s,ww,th,false)>1e-12 || joint(z,main,rest,J,gr,s,ww,th,true)>1e-12)return 3;
 }
 return 0;
}
static int limit=1300,maxDepth=20;static double scales[]={3,1.25,1,6};
static I Dbound;
static void run(Box b,int d){
 b.y=meet(b.y,1-sq(b.a*Dbound));if(b.y.l>b.y.h){hist[1]++;return;}
 if(Dbound.l>0)b.a=meet(b.a,root(pos(1-b.y))/Dbound);if(b.a.l>b.a.h){hist[1]++;return;}
 if(open)return;
 I di=1/sq(b.b);double nlo=ceil(di.l),nhi=floor(di.h);if(nlo>nhi){hist[1]++;return;}
 b.b=meet(b.b,1/root(I(nlo,nhi)));
 nodes++;if(nodes>limit){++open;return;}
 int h=check(b);if(h){hist[h]++;return;}
 if(d>=maxDepth){open++;if(false)printf("OPEN %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g\n",b.a.l,b.a.h,b.y.l,b.y.h,b.m.l,b.m.h,b.b.l,b.b.h);return;}
 I* x[]={&b.a,&b.y,&b.m,&b.b};int dim=0;
 for(int j=1;j<4;j++)if((x[j]->h-x[j]->l)*scales[j]>(x[dim]->h-x[dim]->l)*scales[dim])dim=j;
 I old=*x[dim];double m=(old.l+old.h)*.5; x[dim]->h=m;run(b,d+1);*x[dim]=I(m,old.h);run(b,d+1);
}
static int supplied_cli(int argc,char** argv){
 if(argc<6)return 2;int k=atoi(argv[1]),j=atoi(argv[2]),loN=atoi(argv[3]),hiN=atoi(argv[4]);panels=atoi(argv[5]);partitions=argc>6?atoi(argv[6]):16;maxDepth=argc>7?atoi(argv[7]):34;limit=argc>8?atoi(argv[8]):15000;
 init_exp();I a=meet(I(k/64.,(k+1)/64.),I(dec(.24).l,dec(.94).h)),d(j/16.,(j+1)/16.),y=1-sq(a*d);
 if(y.h<=0){puts("open 0");return 0;}
 if(argc>=13){a=meet(a,I(dec(atof(argv[9])).l,dec(atof(argv[10])).h));d=meet(d,I(dec(atof(argv[11])).l,dec(atof(argv[12])).h));y=1-sq(a*d);if(y.h<=0){puts("open 0");return 0;}}
 I x=a*d*root(I(loN)/I(y.h));if((x-logint(1+x)).l<2.5){puts("small entropy not precluded");return 1;}
 Dbound=d;Box b{a,meet(y,I(0,1)),I(0,1),1/root(I(loN,hiN))};
 run(b,0);printf("nodes %lld dead %lld drift %lld angular %lld spike %lld open %lld\n",nodes,hist[1],hist[2],hist[3],hist[5],open);return open?1:0;
}
extern "C" __declspec(dllexport) int tz_angular(int nlo,int nhi,double al,double ah,
       double yl,double yh,double xl,double xh,double qlo,double qhi,double prod,
       double mlo,double mhi,int pp,int sub,int dep,int budget,double* result){
    try{
        static bool ready=false;if(!ready){init_exp();ready=true;}
        if(nlo<5||nhi<nlo||al<.2||ah>=1.-1.e-10||yl<1.||yh<yl)return 0;
        suppliedX=I(xl,xh);suppliedQ=I(qlo,qhi);
        entropyFloor=std::max(0.,-logpt(std::max(1.e-38,std::min(1.,prod))).h);
        I a(al,ah),y=1/I(yl,yh),d=root(pos(1-y))/a;
        Dbound=d;panels=pp;partitions=sub;maxDepth=dep;limit=budget;open=0;nodes=0;
        for(auto& h:hist)h=0;
        run(Box{a,y,I(mlo,mhi),1/root(I(nlo,nhi))},0);
        result[0]=static_cast<double>(nodes);return open?0:1;
    }catch(...){result[0]=-1;return -1;}
}
