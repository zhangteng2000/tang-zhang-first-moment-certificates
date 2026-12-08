#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <sstream>
#include <vector>
#include "mpbounds.hpp"
#include <gmpxx.h>
using iv::R;
using namespace iv;
R power(R x,int n){R y(1);while(n){if(n&1)y=y*x;n>>=1;if(n)x=sq(x);}return y;}
double scalar_power(double x,int n,bool upper){double y=1;while(n){if(n&1)y=upper?up(y*x):std::max(0.,dn(y*x));n>>=1;if(n)x=upper?up(x*x):std::max(0.,dn(x*x));}return y;}
double scalar_root(double x,int n,bool upper){
  if(x==0)return 0;if(n==1)return x;
  double y=std::pow(x,1./n);
  if(std::isfinite(y)&&y>0){for(int i=0;i<32;++i){
    double py=scalar_power(y,n,!upper);
    if(upper?py>=x:py<=x)return y;
    y=upper?up(y):dn(y);if(y<=0)break;
  }}
  thread_local MP p;auto rnd=upper?MPFR_RNDU:MPFR_RNDD;
  mpfr_set_d(p.a,x,MPFR_RNDN);mpfr_rootn_ui(p.b,p.a,n,rnd);return mpfr_get_d(p.b,rnd);
}
R root(R x,int n){
  x=pos(x);return R(scalar_root(x.l,n,false),scalar_root(x.h,n,true));
}
R sqrtpos(R x){R y=rt(pos(x));return R(std::max(0.,y.l),y.h);}
// Degree-uniform geometric concentration, independently checked in
// matrix/geometric_concentration.tex and its exact rational companion.
R concentration(int N){return N>=120?R(33)/25:N>=48?R(13)/10:N>=30?R(32)/25:N>=20?R(5)/4:N>=12?R(6)/5:R(11)/10;}
using Box=std::array<double,6>;

R reflected_gap(int N,R a,R s,R x){
  s=R(s.h);x=R(x.h);R h=1-sq(a),d=sq(a)+2*a*h*x+sq(h)*s,L=1+N*h*(1-a*x/2);
  R da=2*a+2*x*(1-3*sq(a))-4*a*h*s,La=N*(-2*a+(3*sq(a)-1)*x/2);
  R sign=N*da*L-2*d*La;
  if(sign.h<0)a=R(a.l);else if(sign.l>0)a=R(a.h);
  h=1-sq(a);d=sq(a)+2*a*h*x+sq(h)*s;L=1+N*h*(1-a*x/2);
  return power(d,N)-sq(L);
}
R reflected_log_gap(int N,R a,R x){
  // This expression decreases in a and x on 0<a<1, 0<=x<=1.
  a=R(a.h);x=R(x.h);R h=1-sq(a),refl=1+N*h*(1-a*x/2);
  return L(refl)-N*a*(1+a)*x;
}
int contract(int N,Box &b){
  const R amin=R(1667)/5000,smin=R(21)/20;
  if(b[1]<amin.l||b[3]<smin.l)return 1;
  b[0]=std::max(b[0],amin.l);b[2]=std::max(b[2],smin.l);
  b[4]=std::max(b[4],0.);b[5]=std::min(b[5],1.);
  R width=1-R(b[0]);
  if((N*width).h<=.01 && (6*N*(N-1)*width).h<=(4*(R(b[2])-1)).l)return 2;
  R acut=1-R(1)/(20*N*N);if(b[0]>=acut.h)return 2;
  b[1]=std::min(b[1],acut.h);
  R a(b[0],b[1]);
  b[3]=std::min(b[3],((N*sq(R(b[1]))+1+R(2)/N)/sq(1+R(b[1]))).h);
  b[5]=std::min(b[5],sqrtpos(R(b[3])/concentration(N)).h);
  if(b[0]>b[1]||b[2]>b[3]||b[4]>b[5])return 3;
  R s(b[2],b[3]),x(b[4],b[5]);
  if(reflected_gap(N,a,s,x).h<0||reflected_log_gap(N,a,x).l>0)return 4;
  if(reflected_gap(N,a,s,R(b[4])).h<0){
    double l=b[4],h=b[5];for(int it=0;it<10;++it){double mid=(l+h)/2;if(reflected_gap(N,a,s,R(mid)).h<0)l=mid;else h=mid;}b[4]=l;
  }
  if(reflected_log_gap(N,a,R(b[4])).l>0){
    double l=b[4],h=b[5];for(int it=0;it<10;++it){double mid=(l+h)/2;if(reflected_log_gap(N,a,R(mid)).l>0)l=mid;else h=mid;}b[4]=l;
  }
  // The arithmetic reflection gap increases in s.  These are one-sided
  // contractions; rejected portions have a strictly negative upper bound.
  if(reflected_gap(N,a,R(b[2]),R(b[5])).h<0){
    double l=b[2],h=b[3];for(int it=0;it<10;++it){double mid=(l+h)/2;if(reflected_gap(N,a,R(mid),R(b[5])).h<0)l=mid;else h=mid;}b[2]=l;
  }
  if(reflected_log_gap(N,R(b[0]),R(b[5])).l>0){
    double l=b[0],h=b[1];for(int it=0;it<10;++it){double mid=(l+h)/2;if(reflected_log_gap(N,R(mid),R(b[5])).l>0)l=mid;else h=mid;}b[0]=l;
  }
  return 0;
}
// Exact finite-list quartic minimum: one prescribed ceiling, no profile search.
std::pair<double,int> finite_variance_lower(int N,double ell_value,double s_value){
  mpq_class e(ell_value),ss(s_value),S=N*(1-e),Q=N*(ss-2*e+e*e),ratio=S*S/Q;
  if(!(e>0&&e<1&&ss>=1&&Q>=S*S/N&&Q<=S*S))throw std::runtime_error("infeasible finite radial moments");
  ratio.canonicalize();mpz_class ceiling;
  mpz_cdiv_q(ceiling.get_mpz_t(),ratio.get_num().get_mpz_t(),ratio.get_den().get_mpz_t());
  int count=ceiling.get_si();R ell(ell_value),s(s_value),SS=N*(1-ell),fourth;
  if(count==1)fourth=((N-1)*power(ell,4)+power(ell+SS,4))/N;
  else{
    R QQ=N*(s-2*ell+sq(ell)),vv=pos(QQ/count-sq(SS/count));
    R alpha=SS/count-sqrtpos((count-1)*vv),beta=SS/count+sqrtpos(vv/(count-1));
    fourth=((N-count)*power(ell,4)+power(ell+alpha,4)+(count-1)*power(ell+beta,4))/N;
  }
  return {pos(fourth-sq(s)).l,count};
}
R canonical_reflection_gap(int N,R a,R s,R x){
  x=R(x.h);R h=1-sq(a),tau=sqrtpos((s-1)/(N-1));
  R aa=a+h*(1-tau),bb=a+h*(1+(N-1)*tau);
  if((tau*bb-2*a*(1-x)).l>=0){
    s=R(s.l);tau=sqrtpos((s-1)/(N-1));
    aa=a+h*(1-tau);bb=a+h*(1+(N-1)*tau);
    R tt=sq(bb)-2*N*a*h*(1-x);
    if(tt.l>0)return 2*(N-1)*L(aa)+L(tt)-2*L(1+N*h*(1-a*x/2));
  }
  R d=sq(a)+2*a*h*x+sq(h)*s,U=sq(aa);
  if(U.l<=0||d.l<=0)return R(-INFINITY,INFINITY);
  R capped=U+N*pos(d-U);
  return lo(N*L(d),(N-1)*L(U)+L(capped))-2*L(1+N*h*(1-a*x/2));
}
struct Reference{std::array<R,3> radii;std::array<int,3> counts;R fourth;};
Reference finite_reference(int N,double ell_value,double s_value){
  mpq_class e(ell_value),ss(s_value),S=N*(1-e),Q=N*(ss-2*e+e*e),ratio=S*S/Q;
  ratio.canonicalize();mpz_class ceiling;
  mpz_cdiv_q(ceiling.get_mpz_t(),ratio.get_num().get_mpz_t(),ratio.get_den().get_mpz_t());
  int count=ceiling.get_si();R ell(ell_value),s(s_value),SS=N*(1-ell);Reference ref;
  if(count==1){ref.radii={ell,ell+SS,R(1)};ref.counts={N-1,1,0};}
  else{
    R QQ=N*(s-2*ell+sq(ell)),vv=pos(QQ/count-sq(SS/count));
    ref.radii={ell,ell+SS/count-sqrtpos((count-1)*vv),ell+SS/count+sqrtpos(vv/(count-1))};
    ref.counts={N-count,1,count-1};
  }
  ref.fourth=R(0);for(int i=0;i<3;++i)ref.fourth=ref.fourth+ref.counts[i]*power(ref.radii[i],4)/N;
  return ref;
}
R corrected_g_box(int N,const Reference&ref,double ell,double sl,double sh,double theta_value){
  // Ordinary floating point chooses a split only; it proves no inequality.
  double approximate_fourth=0,logF=0,Sminus=0;
  for(int i=0;i<3;++i){double r=(ref.radii[i].l+ref.radii[i].h)/2,y=r*r,c=1+theta_value*y;
    approximate_fourth+=ref.counts[i]*y*y/N;logF+=ref.counts[i]*std::log(c);Sminus+=ref.counts[i]*y/c;}
  double kl=theta_value*theta_value/648,ks=27*theta_value/2048,sigma=sh-sl;
  double left=std::max(0.,approximate_fourth-sl*sl),right=std::max(left,(N-1)*std::pow(sh-ell*ell,2));
  for(int it=0;it<40;++it){
    double mid=(left+right)/2,delta=std::max(0.,mid+sl*sl-approximate_fourth);
    double A0=Sminus+N*ks*delta+N*sigma,c=6/(A0*theta_value);
    double peak=(10*c+20)/(std::sqrt(9*c*c-8*c+144)+3*c-8);
    double kj=theta_value*theta_value/6*(peak*peak+(c-2)*peak-c-3)/std::pow(1+peak,4);
    double logB=logF+std::log(A0)-1+Sminus/A0+N*kj*delta+N*(theta_value+1/A0)*sigma-std::log(N*sl);
    double spread=std::sqrt(mid/(N-1)),low=sh-spread,high=sh+(N-1)*spread;
    double logC=(N-2)*std::log1p(theta_value*low)+std::log1p(theta_value*low*high/sh);
    if(logB<logC)left=mid;else right=mid;
  }
  double split=(left+right)/2;
  double delta_choice=std::max(0.,split+sl*sl-approximate_fourth);
  double a0_value=Sminus+N*ks*delta_choice+N*sigma;
  if(!(a0_value>0&&theta_value>0))throw std::runtime_error("positive search parameters required");
  // From here onward, every operation is an outward interval enclosure.
  R theta(theta_value),Fminus(1),SSminus(0);
  for(int i=0;i<3;++i){R yy=sq(ref.radii[i]),factor=1+theta*yy;
    Fminus=Fminus*power(factor,ref.counts[i]);SSminus=SSminus+ref.counts[i]*yy/factor;}
  R delta=pos(R(split)+sq(R(sl))-ref.fourth),ds=R(sh)-R(sl);
  R a0(a0_value),c=6/(a0*theta);
  R peak=(10*c+20)/(sqrtpos(9*sq(c)-8*c+144)+3*c-8);
  R kj=pos(sq(theta)/6*(sq(peak)+(c-2)*peak-c-3)/power(1+peak,4));
  R B=Fminus*E(L(a0)-1+SSminus/a0+N*kj*delta+N*(theta+1/a0)*ds)/(N*R(sl));
  R spread=sqrtpos(R(split)/(N-1)),low=R(sh)-spread,high=R(sh)+(N-1)*spread;
  if(low.l<=0)throw std::runtime_error("invalid numerical variance split");
  R C=power(1+theta*low,N-2)*(1+theta*low*high/R(sh));
  return root(hi(B,C),N-1);
}
struct Bound{double rhs;int profiles;double endpoint;};
Bound upper(int N,const Box &b,int panels){
  R a(b[0],b[1]),s(b[2],b[3]),x(b[4],b[5]),h=1-sq(a),ell;
  int m=N-1;ell=R((1/(1+a)).l);
  R vlo=R(b[2])-1,U0=1+sqrtpos(m*vlo),L0=1-sqrtpos(vlo/m),P=U0*power(L0,m),rho=1+(s-1)/(1-ell);
  R mu=lo(lo(1,sqrtpos(s/concentration(N))),sqrtpos(2*x/a));
  R contact=(sqrtpos(1+2*a*N*x+sq(a)*N*N*sq(mu))+a*(N-2))/(N+1)*P;
  R me=pos(1-2*a*x+sq(a)*s),fend=lo(P,power(me,N/2)*(N%2?sqrtpos(me):R(1)));
  R endpoint=lo(contact,fend+a*N*mu/(N+1)*P),integral(0);
  std::vector<R> baselines;
  for(int j=0;j<panels;++j){
    double tl=double(j*j)/(panels*panels),th=double((j+1)*(j+1))/(panels*panels);
    R H=(1+tl*(U0-1))*power(1+tl*(L0-1),m);
    R W=N*(1+sq(1-R(tl))*(s-1)/((1+tl*(ell-1))*(1+tl*(rho-1))));
    R physical=N*P*power(1+a-a*tl,m);
    R q1=1-2*a*x*tl+sq(a)*s*sq(R(tl)),q2=1-2*a*x*th+sq(a)*s*sq(R(th));
    R mq=R(0,std::max(q1.h,q2.h))*R(N)/m,mean=N*s*power(mq,m/2)*(m%2?sqrtpos(mq):R(1));
    R baseline=lo(H*W,lo(physical,mean));baselines.push_back(baseline);
    integral=integral+baseline*(sq(R(th))-sq(R(tl)))/2;
  }
  R base_rhs=endpoint+sq(a)*integral;
  if(base_rhs.h<1)return {base_rhs.h,0,endpoint.h};
  auto finite=finite_variance_lower(N,ell.l,s.l);
  R spread(sqrtpos(R(finite.first)/(N-1)).l),upper_s(s.h);
  R low=upper_s-spread,high=upper_s+(N-1)*spread,pair=low*high/upper_s;
  if(low.l<=0)throw std::runtime_error("nonpositive canonical lower entry");
  integral=R(0);
  R refl=1+N*h*(1-a*x/2),avg=sq(a)+2*a*h*x+sq(h)*s;
  R rb=hi(1,root(sq(refl)/(s*avg),m));
  // A common lower bound for the reflected compressed determinant.
  // Exact ell(a) is essential in the logarithmic radial estimate.
  R ell_exact=1/(1+a),delta=1-ell_exact,v=s-1,z=v+sq(delta);
  R log_ref=hi(2*L(refl),2*N*sq(delta)/z*L1(h*z/delta)-2*a*h*N*(1-x));
  R vh=R(s.h)-1;
  R third_over_s=(1+3*vh+R(N-2)/sqrtpos(R(N-1))*vh*sqrtpos(vh))/(1+vh);
  R harmonic=E((log_ref-2*L(a+h*third_over_s))/m);
  rb=hi(rb,harmonic);
  R M=lo(N*a/(1+a),1+sqrtpos(m*v)),vcap=sq(a+h*M);
  rb=hi(rb,root(sq(refl)/vcap,m));
  rb=hi(rb,root(sq(refl)*s/(s+sq(M)*pos(avg-1)),m));
  // Joint lower bound proved in joint_reflection_lower.tex.
  R C=R(9)/(8*sq(h)),B=(sq(1+a)-R(9)/8)/sq(h);
  R A=s-C*(avg-1),bmean=1/avg,S0=A-B*(2*L(refl)/N),joint;
  bool have_joint=false;
  if((B*avg).h<=N){joint=sq(refl)/s*hi(bmean,S0);have_joint=true;}
  else if(B.l>0&&S0.l>bmean.h){
    joint=lo(sq(refl)*S0,bmean*E(N*(A-bmean)/B))/s;have_joint=true;
  }
  if(have_joint)rb=hi(rb,root(pos(joint),m));
  // The sharper scalar inequality is valid for the present 0<a<1 range.
  C=R(43)/(40*sq(h));B=(sq(1+a)-R(43)/40)/sq(h);
  A=s-C*(avg-1);S0=A-B*(2*L(refl)/N);have_joint=false;
  if((B*avg).h<=N){joint=sq(refl)/s*hi(bmean,S0);have_joint=true;}
  else if(B.l>0&&S0.l>bmean.h){
    joint=lo(sq(refl)*S0,bmean*E(N*(A-bmean)/B))/s;have_joint=true;
  }
  if(have_joint)rb=hi(rb,root(pos(joint),m));
  rb=R(rb.l);
  std::vector<double> old_brackets;
  for(int j=0;j<panels;++j){
    double tl=double(j*j)/(panels*panels),th=double((j+1)*(j+1))/(panels*panels),tm=(tl+th)/2;
    R theta(((h.l+h.h)/2)*tm);double bracket=0;
    R first=1+theta*low,second=1+theta*pair;
    R value=root(power(first,N-2)*second,m);
    R slope=pos(value/m*((N-2)*low/first+pair/second)),c0=value-theta*slope;
    for(double he:{h.l,h.h}){R H(he),c1=slope*H-c0+(c0-rb)/H,c2=slope*(1-H);
      for(double te:{tl,th})bracket=std::max(bracket,(c0+c1*te+c2*sq(R(te))).h);
    }
    old_brackets.push_back(bracket);
    R bb(0,std::max(0.,bracket)),weighted=N*s*power(bb,m/2)*(m%2?sqrtpos(bb):R(1));
    R kernel=lo(weighted,baselines[j]);
    integral=integral+kernel*(sq(R(th))-sq(R(tl)))/2;
  }
  R rhs=endpoint+sq(a)*integral;
  if(rhs.h<1)return {rhs.h,finite.second,endpoint.h};
  Reference ref=finite_reference(N,ell.l,s.l);integral=R(0);
  for(int j=0;j<panels;++j){
    double tl=double(j*j)/(panels*panels),th=double((j+1)*(j+1))/(panels*panels),tm=(tl+th)/2;
    R corr=corrected_g_box(N,ref,ell.l,s.l,s.h,up(h.h*tm));double midpoint=0;
    for(double he:{h.l,h.h})midpoint=std::max(midpoint,(corr+R(tm)*((corr-rb)/R(he)-corr)).h);
    R bmid(0,std::max(0.,midpoint)),theta_hi(up(h.h*th));
    R ghi=root(power(1+theta_hi*low,N-2)*(1+theta_hi*pair),m);
    R glower=1+R(h.l)*tl*sq(ell),gv(std::max(1.,glower.l),ghi.h),gp(sq(ell).l,s.h),tv(tl,th);
    R derivative=((1-h)*gv-rb)/h+(h+(1-h)*tv)*gp,D(0,ab(derivative).h);
    R dt=R(th)-R(tl),local_peak=bmid+D*dt/2;
    R bmax(0,std::max(0.,std::min(old_brackets[j],local_peak.h))),K=2*(1-R(h.l))*R(s.h),p=R(m)/2;
    R power1=power(bmax,(m-2)/2)*(m%2?sqrtpos(bmax):R(1));
    R power2=power(bmax,(m-4)/2)*(m%2?sqrtpos(bmax):R(1));
    R second=N*s*(2*p*power1*D+th*(p*(p-1)*power2*sq(D)+p*power1*K));
    R midpoint_panel=dt*tm*N*s*power(bmid,m/2)*(m%2?sqrtpos(bmid):R(1))+power(dt,3)/24*second;
    R old_b(0,std::max(0.,old_brackets[j]));
    R old_weighted=N*s*power(old_b,m/2)*(m%2?sqrtpos(old_b):R(1));
    integral=integral+lo(midpoint_panel,lo(old_weighted,baselines[j])*(sq(R(th))-sq(R(tl)))/2);
  }
  rhs=endpoint+sq(a)*integral;return {rhs.h,finite.second,endpoint.h};
}
int main(int argc,char **argv){
  if(argc<5){std::cerr<<"usage: midpoint_quartic_correction N panels maxnodes input [trace]\n";return 2;}
  int N=std::stoi(argv[1]),panels=std::stoi(argv[2]);long cap=std::stol(argv[3]);
  if(N<20||N>79||panels<=0||panels>32768||(panels&(panels-1))||cap<=0){std::cerr<<"invalid supported degree, panel count or cap\n";return 2;}
  std::ifstream input(argv[4]);std::ofstream trace;if(argc>5)trace.open(argv[5]);
  if(!input||(argc>5&&!trace)){std::cerr<<"input or trace open failed\n";return 2;}
  std::ofstream pending_file;if(argc>6){pending_file.open(argv[6]);if(!pending_file){std::cerr<<"pending file open failed\n";return 2;}}
  struct Work{Box b;int depth;long id,parent;};
  long nodes=0,leaves=0,unresolved=0,serial=0;double worst=0;int deepest=0,job=0;
  auto start=std::chrono::steady_clock::now();Box raw;std::string line;
  while(std::getline(input,line)){
    std::istringstream row(line);row>>std::ws;if(row.eof())continue;
    if(!(row>>raw[0]>>raw[1]>>raw[2]>>raw[3]>>raw[4]>>raw[5])){std::cerr<<"malformed input row\n";return 2;}
    row>>std::ws;if(!row.eof()){std::cerr<<"extra input field\n";return 2;}
    for(double value:raw)if(!std::isfinite(value)){std::cerr<<"nonfinite input\n";return 2;}
    if(raw[0]>raw[1]||raw[2]>raw[3]||raw[4]>raw[5]){std::cerr<<"reversed input interval\n";return 2;}
    ++job;std::vector<Work> stack{{raw,0,++serial,0}};long before=nodes;int pending=0;
    while(!stack.empty()&&nodes-before<cap){auto w=stack.back();stack.pop_back();++nodes;deepest=std::max(deepest,w.depth);Box b=w.b;int rule=contract(N,b);double rhs=0;int axis=-1;double mid=0;
      if(!rule && canonical_reflection_gap(N,R(b[0],b[1]),R(b[2],b[3]),R(b[4],b[5])).h<0)rule=6;
      if(!rule){try{rhs=upper(N,b,panels).rhs;
        // Mesh refinement is a search choice, never an acceptance rule.
        // Independent replay recomputes every integral leaf.
        if(w.depth>=5&&rhs>=1&&rhs<1.3){
          for(int refinement=panels*2;refinement<=8192&&rhs>=1;refinement*=2){
            double previous=rhs;rhs=upper(N,b,refinement).rhs;
            // A search heuristic only: avoid refining a time mesh when
            // parameter-box width is the observed dominant error.
            if(rhs>=1 && rhs-1>=1.5*std::max(0.,previous-rhs))break;
          }
        }
      }catch(const std::exception&){rhs=INFINITY;}
        if(rhs<1){rule=5;worst=std::max(worst,rhs);}else{
          // Splitting is a search heuristic only.  Relative h-sensitivity
          // prevents spending thousands of subdivisions on s while a is wide.
          double widths[3]={(b[1]-b[0])/(1-b[1]),(b[3]-b[2])/std::max(1.,b[2]),b[5]-b[4]};axis=int(std::max_element(widths,widths+3)-widths);mid=(b[2*axis]+b[2*axis+1])/2;
          if(mid==b[2*axis]||mid==b[2*axis+1]||w.depth>=60){rule=9;++pending;if(pending_file){for(double v:b)pending_file<<std::setprecision(17)<<v<<' ';pending_file<<'\n';}}else{Box l=b,r=b;l[2*axis+1]=mid;r[2*axis]=mid;long li=++serial,ri=++serial;stack.push_back({r,w.depth+1,ri,w.id});stack.push_back({l,w.depth+1,li,w.id});}
        }
      }
      if(rule>0&&rule<9)++leaves;
      if(trace){trace<<job<<' '<<w.id<<' '<<w.parent<<' '<<w.depth<<' '<<rule<<' '<<axis<<' '<<std::hexfloat<<mid<<' '<<rhs;for(double v:w.b)trace<<' '<<v;for(double v:b)trace<<' '<<v;trace<<std::defaultfloat<<'\n';}
    }
    pending+=stack.size();if(pending_file){for(const auto&w:stack){for(double v:w.b)pending_file<<std::setprecision(17)<<v<<' ';pending_file<<'\n';}}unresolved+=pending;double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"job "<<job<<" nodes "<<nodes-before<<" pending "<<pending<<" total "<<nodes<<" leaves "<<leaves<<" worst "<<std::setprecision(17)<<worst<<" depth "<<deepest<<" seconds "<<sec<<std::endl;
  }
  std::cout<<"FINAL N "<<N<<" jobs "<<job<<" nodes "<<nodes<<" leaves "<<leaves<<" pending "<<unresolved<<" worst "<<std::setprecision(17)<<worst<<std::endl;
  if(job==0||!input.eof()){std::cerr<<"empty or malformed input\n";return 2;}
  return unresolved?1:0;
}
