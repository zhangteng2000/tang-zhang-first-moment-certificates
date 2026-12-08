#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include "mpbounds.hpp"
#include "tag_simplex.hpp"
#include "tag_mesh.hpp"
#include "kernel_cache.hpp"
#include "tag_early.hpp"
#include "tag_twocenter.hpp"
#include "tag_shape_support.hpp"
#include "tag_integrated.hpp"
using namespace iv;
namespace {
struct Cell {R r,v,del,upperR,u;};
struct Bounds {double constant;std::vector<double> correction;};
struct Cut {double score=INFINITY,rhs=0;std::vector<double> row;};
struct Verifier {
    int size,rows;
    R N,a,s,y,x,M,ell,H;
    const double *A,*b,*rv,*vv,*lr;
    std::vector<Cell> cells;
    taglp::Simplex full;
    std::unique_ptr<taglp::Simplex> removed;
    std::vector<Cut> cuts=std::vector<Cut>(64);
    void keep(int slot,R endpoint,double score,const std::vector<double>& coefficient){
        if(endpoint.h>=1||!std::isfinite(score)||score>=std::min(4.,cuts[slot].score))return;
        auto& c=cuts[slot];c.score=score;c.rhs=((upper(endpoint)-1)/N).h;
        c.row.resize(size);for(int i=0;i<size;i++)c.row[i]=-coefficient[i];
    }
    Verifier(int n,int m,const double *params,const double* aa,const double* bb,
             const double* r,const double* v,const double* logr,int modes):
        size(n),rows(m),N(params[0],params[1]),a(params[2],params[3]),s(params[4],params[5]),
        y(params[6],params[7]),x(params[8],params[9]),M(N-1),ell(1/(1+a)),H(1-sq(a)),
        A(aa),b(bb),rv(r),vv(v),lr(logr),full(m,n,aa,bb) {
        if(modes&2)removed=std::make_unique<taglp::Simplex>(m,n,aa,bb,1-2/(N.l+N.h),false,true);
        double maxr=*std::max_element(rv,rv+n);
        R second=lo(s+rt(pos((N-2)*(y-sq(s))/2)),ell+N*(s-ell)/2);
        for(int j=0;j<n;j+=4){
            auto rs=std::minmax_element(r+j,r+j+4),vs=std::minmax_element(v+j,v+j+4);
            R rr(*rs.first,*rs.second),vr(*vs.first,*vs.second);
            R B(rr.l>second.h?std::min(maxr,second.h):maxr);
            R mean=s+(s-rr)/M,ms=y+(y-sq(rr))/M;
            double mb=(mean.l+mean.h)/2,va=std::max(0.,(ms.l+ms.h)/2-mb*mb);
            double u=std::max(ell.l,std::min(B.h,mb-va/std::max(0x1p-28,B.h-mb)));
            cells.push_back({rr,vr,pos(rr-vr),B,R(u)});
        }
    }
    Bounds certified(const std::vector<double>& f,const std::vector<double>& dual,int deletion,bool average=false){
        for(double objective:f)if(!std::isfinite(objective))throw std::domain_error("nonfinite cost");
        double pc=0;std::vector<double> paid(size,0);
        for(int i=0;i<rows;i++)if(dual[i]>0&&std::isfinite(dual[i])){
            const double* ar=A+static_cast<size_t>(i)*size;const double d=dual[i];
            pc=up(pc+up(d*b[i]));
            for(int j=0;j<size;j++)paid[j]=dn(paid[j]+dn(d*ar[j]));
        }
        double high=-std::numeric_limits<double>::infinity();
        for(int j=0;j<size;j++)high=std::max(high,up(f[j]-paid[j]));
        return {((average?R(1):N)*(R(pc)+R(high))-deletion*R(high)).h,std::move(paid)};
    }
    double total(const std::vector<double>& f){return certified(f,full.dual(f),0).constant;}
    double meanBound(const std::vector<double>& f){return certified(f,full.dual(f),0,true).constant;}
    std::vector<double> logcost(R t){
        std::vector<double> f(size);
        for(int k=0;k<static_cast<int>(cells.size());k++){
            const Cell& g=cells[k];
            double best[4]={-INFINITY,-INFINITY,-INFINITY,-INFINITY};
            for(double sample:{t.l,t.h}){
                R p(sample),p2=sq(p);
                R b1=1-2*p*g.v+p2*sq(g.r),b2=sq(1-p*g.r)+2*p*g.del;
                double low=std::max(0.,std::max(b1.l,b2.l)),high=std::min(b1.h,b2.h);
                R anchor(std::max(0x1p-90,(low+std::max(low,high))*.5));
                R log=L(anchor);R inv=1/anchor;
                for(int i=0;i<4;i++){
                    int j=4*k+i;R vertex=1-2*p*R(vv[j])+p2*sq(R(rv[j]));
                    best[i]=std::max(best[i],((log+(vertex-anchor)*inv)/2).h);
                }
            }
            for(int i=0;i<4;i++)f[4*k+i]=best[i];
        }
        return f;
    }
    double reflectedProduct(R b){
        R k=1-a*b;std::vector<double> z(size);
        for(int j=0;j<static_cast<int>(cells.size());j++){
            const auto& g=cells[j];
            R span=sq(b)+2*b*k*g.v+sq(k)*sq(g.r);
            R anchor(std::max(0x1p-90,(std::max(0.,span.l)+std::max(0.,span.h))*.5));
            R lg=L(anchor),den=1/anchor;
            for(int t=0;t<4;t++){
                const int id=4*j+t;R val=sq(b)+2*b*k*R(vv[id])+sq(k)*sq(R(rv[id]));
                z[id]=((lg+(val-anchor)*den)/2).h;
            }
        }
        return E(R(total(z))).h;
    }
    double radial(const Cell& g,R t){
        R r=g.r,v=g.v,B=g.upperR,u=g.u,w=a*t;
        R remR=N*s-r,remX=N*x-v,ms=pos(N*y-sq(r));
        R mean=s+(s-r)/M,xmean=x+(x-v)/M;
        R avg=1+t*(mean-1),avg2=1-2*w*xmean+sq(w)*(y+(y-sq(r))/M);
        double result=std::min((M*L(R(std::max(avg.h,0x1p-90)))).h,(M*L(R(std::max(avg2.h,0x1p-90)))/2).h);
        R f=1+t*(u-1),T=t/f;
        R t0=R(t.l)/(1+R(t.l)*(u-1)),gap=pos(B-u),z=t0*gap;
        R mom=pos(N*((y-sq(s))+sq(s-u))-sq(r-u));
        R curvature=sq(t0)/(2*(1+2*z/3));
        if(z.l>0x1p-10&&gap.l>0)curvature=hi(curvature,(z-L1(z))/sq(gap));
        R rad=M*L(f)+T*(N*(s-u)+u-r)-curvature*mom;
        R momentMean=pos((y-sq(s))+sq(s-u)+((y-sq(s))+sq(s-u)-sq(r-u))/M);
        R radialMean=L(f)+T*((s-u)+(s-r)/M)-curvature*momentMean;
        rad=lo(rad,M*radialMean);
        R w1=pos(N*(s-1+a*x)-(r-1+a*v));
        R w2=pos(N*(H*y+2*a*x-1)-(H*sq(r)+2*a*v-1));
        R dom=sq(1+t*(B-1)),d1=w1/dom,d2=w2/dom;
        R ratio=1+1/M;
        R rs=pos(N*(y-sq(s))-ratio*sq(r-s)),xs=pos(N*(y-sq(x))-pos(sq(r)-sq(v))-ratio*sq(v-x));
        R rvv=lo(M*mean*xmean+rt(pos(rs*xs)),ms);
        R first1=pos(N*(y-s)-(sq(r)-r)+a*rvv),first2=pos(N*(H*B*y-s)+r-H*B*sq(r)+2*a*rvv);
        auto jensen=[&](R base,R mass,R first){
            R denom=sq((1-t)*mass+t*first);
            if(denom.h>0x1p-60)base=hi(base,sq(mass)*mass/R(denom.h));
            return base;
        };
        d1=jensen(d1,w1,first1);d2=jensen(d2,w2,first2);
        result=std::min(result,(rad-t*(1-t)*d1-sq(t)*d2/2).h);
        R avA=pos(s-1+a*x+((s-r)+a*(x-v))/M);
        R avB=pos(H*y+2*a*x-1+(H*(y-sq(r))+2*a*(x-v))/M);
        R boundMean=radialMean-t*(1-t)*hi(avA/dom,d1/M)-sq(t)*hi(avB/dom,d2/M)/2;
        return std::min(result,(M*boundMean).h);
    }
    double test(int modes,int panels,const double* times,double reflectImag=INFINITY,
                R hyp=1,R gamma=0,R scale=1){
        std::vector<double> lograd(lr,lr+size);double logP=std::min((N*L(s)).h,total(lograd));
        R U=rt(pos((y-sq(s))/M));if((s-U).l>0)logP=std::min(logP,(L(s+M*U)+M*L(s-U)).h);
        R P=E(R(logP));R end=lo(P,E(R(total(logcost(a)))));
        double best=INFINITY;std::vector<double> integral(size,0),invreal(size),baseProfit(size);
        // For every real c, differentiating (1-tc)F(t) gives a tagged
        // residual q_i(q_i-c). Its angular weight depends on the cell and
        // its four barycentric coefficients but not on integration time.
        struct Tilt {R c;std::vector<double> weight;};
        std::vector<Tilt> tilts;
        std::vector<R> cs={R(0),R(1)/a,R(.5),R(2),R(-1),R(4),R(-3),R(1),1/(1+a),1/(a+.5)};
        const double maxradius=*std::max_element(rv,rv+size);
        cs.emplace_back(maxradius*.72);cs.emplace_back(-maxradius*.72);
        if((1-a).l>.00001)cs.push_back(-1/(1-a));
        for(R c:cs){
            Tilt one{c,std::vector<double>(size)};
            for(int k=0;k<static_cast<int>(cells.size());k++){
                const auto& g=cells[k];
                R range=sq(g.r)-2*c*g.v+sq(c);
                R anchor(std::max(0x1p-80,(std::max(0.,range.l)+std::max(0.,range.h))*.5));
                R loganchor=L(anchor),inv=1/anchor;
                for(int i=0;i<4;i++){
                    const int j=4*k+i;
                    R d=sq(R(rv[j]))-2*c*R(vv[j])+sq(c);
                    R logweight=R(lr[j])+(loganchor+(d-anchor)*inv)/2;
                    if(c.l==0&&c.h==0)logweight=2*R(lr[j]);
                    one.weight[j]=E(upper(logweight)).h;
                }
            }
            tilts.push_back(std::move(one));
        }
        R imag=rt(pos(lo(sq(s)-sq(x),(sq(s)-sq(1-a*x))/sq(a))));
        std::vector<double> costs(size);
        for(double lm:{0.,1.,2.,-1.,-2.,3.,-3.}){
            if(lm!=0.&&(!std::isfinite(reflectImag)||std::abs(lm)*reflectImag>=imag.h))continue;
            for(int i=0;i<static_cast<int>(cells.size());i++){
                const auto& g=cells[i];
                double mid=std::clamp((g.v.l+g.v.h)/(g.r.l+g.r.h),-.997,.997);
                R c(mid),den=rt(1-sq(c)),cap=rt(pos(sq(g.r)-sq(g.v)));
                R sqref=hi(1,sq(a)+2*a*H*g.v+sq(H)*sq(g.r));
                R factor=upper(ab(1-R(lm)*(1/sqref-.5)));
                bool tangent=((g.r-c*g.v)/den).l<=cap.h;
                for(int j=4*i;j<4*i+4;j++){
                    R val=tangent?(R(rv[j])-c*R(vv[j]))/den:cap;
                    costs[j]=(val*factor).h;
                }
            }
            R loss=lm==0.?R(0):R(std::abs(lm))*reflectImag;
            imag=lo(imag,pos(R(meanBound(costs))+loss));
        }
        R musq=lo(lo(sq(s),(sq(s)-1+2*a*x)/sq(a)),sq(x)+sq(imag));
        R n=N+1,Rzero=hi(1+N*H*(1-a*x/2),rt(pos(sq(a)+n*H)));
        auto rawBlaschke=[&](R b){
            R small=gamma/(1+N*scale);
            R beta=lo(1,hi(ab((gamma-b)/(1-gamma*b)),ab((small-b)/(1-small*b))));
            return lo(1,(beta+hyp)/(1+beta*hyp));
        };
        struct Cap {R schur,raw,t;};
        auto polarCap=[&](R beta,R w){
            // The bounded analytic quotient H=(z p'-n p)/(p')*
            // takes the value of modulus a/prod|a+(1-a^2)q| at a.
            R t=lo(1,ab(w)/(1-a*beta));
            R v=lo(1,a/Rzero),factor=lo(1,(t+v)/(1+t*v));
            factor=lo(factor,(a+ab(beta))/(1+a*ab(beta)));
            R raw(reflectedProduct(beta));return Cap{factor*raw,raw,t};
        };
        auto mag=[&](R x0,R x1){return rt(pos(sq(x0)+2*x0*x1*x+sq(x1)*musq));};
        auto boundEnd=[&](R w,R f,R J,R b,Cap p,R c0,R c1,R d0,R d1){
            const R D=mag(d0,d1),C=mag(c0,c1);
            R val=C*f+D*J;
            R A=mag(c0-b*d0/n,c1-b*d1/n);
            val=lo(val,A*f+D*p.schur/n);
            // The boundary identity for |p'|^2-|zp'-np|^2 produces a
            // vector-valued Schur function with a marked component.
            if(H.l>0&&ab(w).l>0){
                R k=n*H/sq(w),coef=n*b/(sq(n)+k);
                val=lo(val,mag(c0-coef*d0,c1-coef*d1)*f+D*p.raw/rt(sq(n)+k));
                auto schwarz=[&](R norm,R value){
                    R normMax=upper(norm);
                    if(normMax.l<0x1p-60)return norm;
                    R v=lo(1,upper(value)/normMax);
                    return lo(norm,normMax*(p.t+v)/(1+p.t*v));
                };
                if(ab(b).l>.04){
                    R u0=c0/b,u1=c1/b;
                    R norm=rt(pos(sq(mag(u0,u1))+sq(mag(d0-n*u0,d1-n*u1))/k));
                    // Apply Schwarz-Pick to this scalar row. Its value at
                    // the marked point is known before dividing by Rzero.
                    R at=mag((a-n*w)*u0+w*d0,(a-n*w)*u1+w*d1)/Rzero;
                    val=lo(val,schwarz(norm,at)*p.raw);
                }
                R den=n-a/w;
                if(ab(den).l>.05){
                    R norm=rt(1+sq(a)/(n*H));
                    R B=mag(c0-b*d0/den,c1-b*d1/den);
                    val=lo(val,B*f+(D/ab(den))*norm*p.t*p.raw);
                }
                R opt=n/(sq(n)+k);
                for(double blend:{0.,.35,.7}){
                    R u0=opt*d0,u1=opt*d1;
                    if(blend!=0.){
                        if(ab(b).l<.04)continue;
                        u0=u0*(1-blend)+(c0/b)*blend;
                        u1=u1*(1-blend)+(c1/b)*blend;
                    }
                    R norm=rt(pos(sq(mag(u0,u1))+sq(mag(d0-n*u0,d1-n*u1))/k));
                    R at=mag((a-n*w)*u0+w*d0,(a-n*w)*u1+w*d1)/Rzero;
                    val=lo(val,mag(c0-b*u0,c1-b*u1)*f+schwarz(norm,at)*p.raw);
                }
            }
            return val;
        };
        auto compare=[&](R w,R f,R jabs,R b,Cap pol){
            std::vector<double> cost(size);
            int direction=w.h<0?2:b.h<0?1:0;
            for(size_t index=0;index<tilts.size();index++){
                const auto& tilt=tilts[index];
                R c=tilt.c;
                R endterms=boundEnd(w,f,jabs,b,pol,1-w*c,0,c,N);
                if(endterms.h>=std::min(1.30,best))continue;
                for(int i=0;i<size;i++)cost[i]=up(integral[i]*tilt.weight[i]);
                double required=(endterms+R(total(cost))).h;
                keep(direction*16+static_cast<int>(index),endterms,required,cost);
                best=std::min(best,required);
                if(best<.995)break;
            }
        };
        std::vector<double> minusinv(size);
        for(int i=0;i<size;i++){
            auto& g=cells[i/4];R inv=g.v/sq(g.r);invreal[i]=inv.h;minusinv[i]=-inv.l;
        }
        R invmean=R(meanBound(invreal));
        R zmean=hi(-1+2/N,a-(1+1/N)*invmean);
        R zhigh=lo(1-2/N,a+(1+1/N)*R(meanBound(minusinv)));
        R capd=hi(*std::max_element(rv,rv+size),N*s/2);
        R budget=pos(R(logP)-L(N+1)-N*L(ell));
        capd=lo(capd,ell*E(budget));
        struct Step {R w,dw,tdw;std::vector<double> amp;};
        struct End {int step;R w,f,jabs,b;Cap pol;};
        std::vector<Step> path;std::vector<End> endpoints;
        for(int j=0;j<3*panels;j++){
            int jj=j%panels;bool left=j<panels,right=j>=2*panels,positiveB=left||right;
            if(right&&(1-a).l<=0)break;
            if(j==2*panels)std::fill(integral.begin(),integral.end(),0.);
            R tau(times[jj],times[jj+1]);R wpanel=left?a*tau:right?-(1-a)*tau:a+tau;
            auto logs=logcost(wpanel);
            Bounds fst,sec;
            if(modes&1)fst=certified(logs,full.dual(logs),1);
            if(modes&2)sec=certified(logs,removed->dual(logs),1);
            R dt=left||right?sq(left?a:1-a)*(sq(R(times[jj+1]))-sq(R(times[jj])))/2:
                (R(times[jj+1])-R(times[jj]))*(2*a+R(times[jj])+R(times[jj+1]))/2;
            R dw=(R(times[jj+1])-R(times[jj]))*(left?a:right?1-a:R(1));
            path.push_back({wpanel,dw,dt,std::vector<double>(size)});
            for(int k=0;k<static_cast<int>(cells.size());k++){
                const auto& g=cells[k];
                R ms=y+(y-sq(g.r))/M,vmean=x+(x-g.v)/M;
                R avg=1-2*wpanel*vmean+sq(wpanel)*ms;
                double condition=left?radial(g,tau):(M*L(R(std::max(avg.h,0x1p-90)))/2).h;
                double l[4]={condition,condition,condition,condition};
                auto improve=[&](const Bounds& v){double m=0,trial[4];
                    for(int i=0;i<4;i++){trial[i]=up(v.constant-v.correction[4*k+i]);m+=trial[i]-l[i];}
                    if(m<0)for(int i=0;i<4;i++)l[i]=trial[i];
                };
                if(modes&1)improve(fst);
                if(modes&2)improve(sec);
                for(int i=0;i<4;i++){
                    int id=4*k+i;
                    R fac=E(R(l[i]));
                    path.back().amp[id]=fac.h;
                    integral[id]=up(integral[id]+(dt*fac).h);
                }
            }
            if(left&&jj+1==panels){
                R T=rawBlaschke(0),jel=a*P*T/(N+1);
                Cap cap{a*P*T,P,a};
                endpoints.push_back({j,a,end,jel,R(0),cap});
                compare(a,end,jel,R(0),cap);
                if(best<1)return best;
            }else if(!left&&jj+1==panels){
                // At z=-1, Re[-p'(z)/p(z)] >= 1/(1+a)+N/2.
                // The bound passes to boundary zeros by continuity.
                R b=right?R(1):R(-1),w=a-b,f=E(R(total(logcost(w))));
                R Jcap=f/(1/ab(w)+N/2);Cap cap{f,f,R(1)};
                endpoints.push_back({j,w,f,Jcap,b,cap});compare(w,f,Jcap,b,cap);
            }else if(times[jj+1]>=.12){
                R t(times[jj+1]),w=left?a*t:right?-(1-a)*t:a+t,beta=left?a*(1-t):right?a+(1-a)*t:-t,base=1+sq(beta);
                R ds=base-2*beta*(N/(N-2))*(positiveB?zmean:zhigh);
                R raw=R(logP)-L(N+1)+L(base)+(N-2)*L(R(std::max(ds.h,0x1p-90)))/2;
                raw=lo(raw,R(logP)-L(N+1)+(N-2)*L1(ab(beta))+L(base));
                R bb=upper(capd),el=lower(ell);
                if(left&&bb.l>el.h){
                    R fl=L(1+t*(el-1)),fh=L(1+t*(bb-1));
                    R credit=pos(R(logP)-L(N+1)-N*L(el));
                    raw=lo(raw,N*fl+credit*(fh-fl)/(L(bb)-L(el)));
                }
                // Couple the product P and the raw centroid through one
                // common dual estimate of sum [log r + c Re(1/q)].
                R anchor(std::max(.05,ds.h)),coef=beta*(N+1)/(N*anchor);
                for(int i=0;i<size;i++)baseProfit[i]=(R(lr[i])+coef*R(positiveB?invreal[i]:-minusinv[i])).h;
                R unc=base-2*beta*a*N/(N-2);
                R coupled=R(total(baseProfit))-L(N+1)+L(base)+(N-2)*(L(anchor)+(unc-anchor)/anchor)/2;
                raw=lo(raw,coupled);
                R f=E(R(total(logcost(w)))),jcost=ab(w)*E(upper(raw));
                Cap pol=polarCap(beta,w);
                R den=1+N*(1-a*beta)/(1+ab(beta));
                // An upper bound for 1-2b E Re z+b^2 enters the positive
                // inverse. For b>=0 it uses the lower centroid bound.
                R centroid=1-2*beta*(positiveB?zmean:zhigh)+sq(beta);
                if(centroid.h>0)
                    den=hi(den,1+N*(1-a*beta)*(1+(1-sq(beta))/upper(centroid))/2);
                jcost=lo(jcost,ab(w)*rawBlaschke(beta)*pol.raw/den);
                endpoints.push_back({j,w,f,jcost,beta,pol});
                compare(w,f,jcost,beta,pol);
                if(best<.995)return best;
            }
        }
        if(best<1)return best;
        // Centre at the actual complex mean. For every complex xi,
        // (1-t xi) G'=-t sum (q_i-mu)(q_i-xi) F_i,
        // G=(1-t mu)F+(N+1)mu J. The choice of xi may change by panel.
        std::vector<R> centres={R(0),R(-1),R(1),R(2),R(-3),R(maxradius*.78),R(-maxradius*.78)};
        std::vector<std::vector<double>> weights(centres.size()+1,std::vector<double>(size));
        for(int k=0;k<static_cast<int>(cells.size());k++){
            auto& g=cells[k];
            double ratio=std::max(-.997,std::min(.997,(g.v.l+g.v.h)/(g.r.l+g.r.h)));
            R slope(ratio),den=rt(1-sq(slope));
            R ucap=rt(pos(sq(g.r)-sq(g.v)));
            R broad=sq(g.r)-2*x*g.v+musq+2*imag*ucap;
            R am(std::max(0x1p-70,(std::max(0.,broad.l)+std::max(0.,broad.h))*.5));
            R lm=L(am),im=1/am;
            for(int i=0;i<4;i++){
                int idx=4*k+i;R r(rv[idx]),v(vv[idx]);
                R affine=(r-slope*v)/den;
                // Either a constant cap or an affine Lorentz-cone tangent
                // is valid on the whole cell. Select a scheme per cell.
                if(ucap.h<((g.r-slope*g.v)/den).l)affine=upper(ucap);
                R dm=sq(r)-2*x*v+musq+2*imag*affine;
                R jm=(lm+(dm-am)*im)/2;
                weights.back()[idx]=E(upper(jm)).h;
                for(int l=0;l<static_cast<int>(centres.size());l++){
                    R c=centres[l],cr=sq(g.r)-2*c*g.v+sq(c);
                    R ac(std::max(0x1p-70,(std::max(0.,cr.l)+std::max(0.,cr.h))*.5));
                    R dc=sq(r)-2*c*v+sq(c);
                    R lc=c.l==0&&c.h==0?R(lr[idx]):(L(ac)+(dc-ac)/ac)/2;
                    weights[l][idx]=E(upper(jm+lc)).h;
                }
            }
        }
        size_t epos=0;std::vector<double> accum(size,0.),cost(size),chosen(size);
        double sumcost=0;
        for(int j=0;j<static_cast<int>(path.size());j++){
            if(j==2*panels){sumcost=0;std::fill(accum.begin(),accum.end(),0.);}
            const auto& step=path[j];double win=INFINITY;
            for(size_t l=0;l<weights.size();l++){
                R factor=step.dw;
                if(l<centres.size()){
                    R denom=ab(1-step.w*centres[l]);if(denom.l<=.025)continue;
                    factor=step.tdw/lower(denom);
                }
                for(int i=0;i<size;i++)cost[i]=up(up(step.amp[i]*weights[l][i])*factor.h);
                double bound=total(cost);
                if(bound<win){win=bound;chosen=cost;}
            }
            if(!std::isfinite(win))break;
            sumcost=up(sumcost+win);for(int i=0;i<size;i++)accum[i]=up(accum[i]+chosen[i]);
            if(epos<endpoints.size()&&endpoints[epos].step==j){
                const auto& e=endpoints[epos++];
                R endterms=boundEnd(e.w,e.f,e.jabs,e.b,e.pol,1,-e.w,0,n);
                endterms=lo(endterms,lo(s,mag(1,-a))*e.f+rt(pos(musq))*e.pol.schur);
                if(endterms.h<1.3){
                    double joint=total(accum);
                    keep(48+(e.w.h<0?2:e.b.h<0?1:0),endterms,(endterms+R(joint)).h,accum);
                    best=std::min(best,(endterms+R(std::min(sumcost,joint))).h);
                    if(best<1)return best;
                }
            }
        }
        if(best>=1&&x.l>=0&&y.l<8&&a.h<.988){
            R jbound=a*P*rawBlaschke(0)/(N+1);
            best=std::min(best,tagpair::compare(*this,path,panels,times,imag,jbound,18));
        }
        return best;
    }
    bool empty(){
        if(full.usable)return false;
        taglp::Simplex slack(rows,size,A,b,1,true);
        std::vector<double> target(size+1,0);target.back()=-1;
        return certified(std::vector<double>(size,0),slack.dual(target),0).constant<0;
    }
};
#include "tag_source_support.hpp"
bool reflect(tagmesh::Grid& g,Verifier& m,double& imaginaryLoss,
             R logK=R(0,INFINITY),R imRange=R(0,INFINITY),bool richer=false){
    R N=g.N,n=N+1,a=g.a,h=g.h,x=g.x;
    R PF=E(R(m.total(g.refUpper)));if(!std::isfinite(PF.h)||PF.h>1.e40)return false;
    std::vector<double> neg(g.r.size());for(size_t i=0;i<neg.size();i++)neg[i]=-g.wl[i];
    R W(-m.meanBound(neg),m.meanBound(g.wh)),ar(-1,1),one=1-1/N;
    R normalizedGap(INFINITY);
    if(h.l>0){
        double umax=m.meanBound(g.scaledLogHi);
        if(umax<0)return true;
        R z=upper(N*h*R(umax));
        if(std::isfinite(z.h)&&z.h<90){
            PF=upper(lo(PF,E(z/2)));
            R exrel=z.h>1.e-6?(E(z)-1)/z:1+z*E(z)/2;
            normalizedGap=upper(N*(R(umax)*upper(exrel)-1));
            if(normalizedGap.h<0)return true;
        }
        std::vector<double> minusReal(g.r.size());
        for(size_t i=0;i<minusReal.size();i++)minusReal[i]=-g.scaledRealLo[i];
        R normW(-m.meanBound(minusReal),m.meanBound(g.scaledRealHi));
        R stableW=1-h*normW;
        W=R(std::max(W.l,stableW.l),std::min(W.h,stableW.h));
        if(W.l>W.h)return true;
    }
    SourceMeasure support(g,m);
    ar=support.trace;if(ar.l>ar.h)return true;
    R den,src,alpha,drift,K;
    for(int j=0;j<9;j++){
        den=lower(1+N*(1-a*ar));if(den.l<=0)return false;
        K=upper(PF/den);
        if(std::isfinite(logK.h))K=upper(lo(K,E(upper(logK))));
        if(K.h<1)return true;
        src=(K-1/K)/N;alpha=rt(pos(1-2*a*ar+sq(a)))/den;
        drift=(1/N+a*pos(1-sq(ar)))/den;
        if(j==8)break;
        ar=R(std::max({ar.l,(lower(W)-alpha).l,(a+h*x/2-src).l,((lower(W)-drift)/one).l}),
             std::min({ar.h,(upper(W)+alpha).h,(a+h*x/2+src).h,((upper(W)+drift)/one).h}));
        if(ar.l>ar.h)return true;
    }
    R loss=src+alpha;
    if(h.l>0)imaginaryLoss=(loss/h).h;
    R im2=R(0,lo(pos(sq(g.s)-sq(x)),pos(sq(g.s)-sq(1-a*x))/sq(a)).h);
    im2=R(std::max(im2.l,sq(imRange).l),std::min(im2.h,sq(imRange).h));
    if(im2.l>im2.h)return true;
    R rhs=sq(a)+a*h*x-sq(h)*N*(sq(x)-im2)/12;
    R e2=2*alpha+N*sq(alpha)+(sq(K)-1/sq(K))/N;
    R metric=1+N*h,t=upper(sq(PF)),gap=t-metric;
    if(std::isfinite(normalizedGap.h))gap=R(0,std::min(gap.h,(h*normalizedGap).h));
    if(gap.h<0)return true;
    R absL2=sq(1-a*x/2)+sq(a)*im2/4;
    R perp=sq(N)*n*h*sq(h)*absL2;
    R free=metric*gap-perp;
    if(free.h<0)return true;
    R err=rt(pos((1-metric/t)*free))/(N*metric);
    R offset=a-a*h/metric,coef=h*(sq(a)+n*h/2)/metric;
    support.append(g,alpha,src);
    const R lims[]={a+loss,-a+loss,one*(a+src)+drift,one*(-a+src)+drift,rhs+e2,-rhs+e2,offset+err,-offset+err};
    for(int j=0;j<8;j++){
        g.b.push_back(lims[j].h);
        for(size_t i=0;i<g.r.size();i++){
            R v(g.v[i]),w(g.wl[i],g.wh[i]);
            R entry=j==0?w-h*v/2:j==1?-w+h*v/2:j==2?w-one*h*v/2:j==3?-w+one*h*v/2:
                j==4?R(g.secondLo[i]):j==5?-R(g.secondHi[i]):j==6?w-coef*v:-w+coef*v;
            g.A.push_back(entry.l);
        }
    }
    if(h.l>0){
        R scale=(sq(a)+n*h/2)/metric,center=g.ell+a/metric;
        for(int sg:{-1,1}){
            g.b.push_back((sg*g.ell+upper(loss/h)).h);
            for(size_t i=0;i<g.r.size();i++){
                R z(g.scaledRealLo[i],g.scaledRealHi[i]);
                g.A.push_back((sg*(z+R(g.v[i])/2)).l);
            }
            g.b.push_back((sg*center+upper(err/h)).h);
            for(size_t i=0;i<g.r.size();i++){
                R z(g.scaledRealLo[i],g.scaledRealHi[i]);
                g.A.push_back((sg*(z+scale*R(g.v[i]))).l);
            }
        }
    }
    if(richer&&std::isfinite(logK.h)){
        R highDen=rt(pos(sq(n)-2*n*a*N*ar+sq(a*N)));
        const R lowerLog=(lower(logK)+L(lower(den)))/N,upperLog=(upper(logK)+L(upper(highDen)))/N;
        g.b.push_back((-lowerLog).h);for(double u:g.refUpper)g.A.push_back(-u);
        g.b.push_back(upperLog.h);for(double l:g.refLower)g.A.push_back(l);
    }
    if(richer&&h.l>0&&absL2.l>0&&t.h<1.e30){
        // The full ball Schwarz derivative includes all unmarked source
        // columns.  Their contribution is at least 2 D n h log K.
        R fullFree=free-2*metric*n*h*lower(logK);
        if(fullFree.h<0)return true;
        // Project the ball automorphism orthogonally to its value at a,
        // divide by the disk coordinate u, and apply Schwarz-Pick again.
        R Im=rt(pos(im2)),Lre=1-a*x/2,invr=Lre/absL2,invi=a*Im/(2*absL2);
        R lowR=metric+perp/metric;
        R rangeR(lowR.l,t.h);
        if(rangeR.l>rangeR.h)return true;
        R T=1-metric/rangeR;T=lo(1,hi(0,T));
        R K0=rt(pos(metric*gap/(n*h)));
        R W=upper(K0/(N*h*rt(absL2)));
        if(W.h<1)return true;
        R tolerance=upper(T*pos(W-1/W)/N);
        R Cre=a+(1-2*sq(a))*x/2+a*N*h*(sq(x)-im2)/12;
        R Cim=(1-2*sq(a))*Im/2+a*N*h*x*Im/6;
        R target=a-a*h*Lre/rangeR-T*(Cre*invr-Cim*invi)/N;
        R cr=T*a*h*invr/(3*N),ci=upper(ab(T*a*h*invi/(3*N)));
        for(int sign:{1,-1}){
            g.b.push_back((sign*target+tolerance).h);
            for(int i=0;i<m.size;i++){
                const auto& cell=m.cells[i/4];
                R real2(g.q2lo[i],g.q2hi[i]);
                R imag2=2*ab(cell.v)*rt(pos(sq(cell.r)-sq(cell.v)));
                R ent=R(g.wl[i],g.wh[i])-h*R(g.v[i])/2-cr*real2;
                g.A.push_back((sign*ent-ci*imag2).l);
            }
        }
    }
    if(richer&&h.l>0&&K.h<2.e5){
        R h2=sq(h),h3=h*h2,a2=sq(a),N3=N+3;
        R im=rt(pos(im2)),yy=1+lo(pos(sq(K)-1)/N,pos(free)/(metric*n*h*N));
        R rad=3*(yy-sq(a+h*x/2)-h2*im2/4)/h2;
        R dyy=lo(pos(sq(K)-1)/N,pos(free)/(metric*n*h*N));
        rad=lo(rad,upper(3*(dyy/h+1-a*x)/h-3*(sq(x)+im2)/4));
        if(rad.h<0)return true;
        R center=N3*(sq(x)-im2)/4;
        for(int sg:{-1,1}){
            g.b.push_back((sg*center+rad).h);
            for(int i=0;i<m.size;i++)g.A.push_back((sg*R(g.q2lo[i],g.q2hi[i])).l);
        }
        R e1=(K-1/K)/N,e2=(sq(K)-1/sq(K))/N,e3=(K*sq(K)-1/(K*sq(K)))/N;
        R rho3=3*alpha+3*N*sq(alpha)+sq(N)*alpha*sq(alpha)+e3;
        R r10=a+h*x/2,r20=a2+a*h*x-N*h2*(sq(x)-im2)/12;
        R r30=a*a2+3*a2*h*x/2-N*a*h2*(sq(x)-im2)/4;
        R b2=a*h2-N*h3*x/8,b3=h3/4,i2=N*h3*im/8;
        for(int sg:{-1,1}){
            g.b.push_back((sg*r30+rho3).h);
            for(int i=0;i<m.size;i++){
                R val=R(g.w3lo[i],g.w3hi[i])-b2*R(g.q2lo[i],g.q2hi[i])-b3*R(g.q3lo[i],g.q3hi[i]);
                g.A.push_back((sg*val-i2*R(g.i2cap[i])).l);
            }
        }
        // The harmonic extension of each degree-three Fejer kernel is
        // nonnegative on the disk containing every reciprocal source.
        for(double ct:{-1.,-.75,-.5,0.,.5,.75,1.}){
            R ct0(ct),c1=3*ct0/2,c2=2*sq(ct0)-1,c3=(4*sq(ct0)*ct0-3*ct0)/2;
            R slack=ab(c1)*e1+ab(c2)*e2+ab(c3)*e3;
            R target=1+c1*r10+c2*r20+c3*r30+slack;
            R v2=c2*h2/3+c3*b2,v3=c3*b3,off=ab(c3)*i2;
            g.b.push_back(target.h);
            for(int i=0;i<m.size;i++)
                g.A.push_back((-v2*R(g.q2lo[i],g.q2hi[i])-v3*R(g.q3lo[i],g.q3hi[i])-off*R(g.i2cap[i])).l);
        }
    }
    return false;
}
}
extern "C" __declspec(dllexport) int tz_tag(int size,int rows,const double* params,
        const double* A,const double* b,const double* r,const double* v,const double* logupper,
        int modes,int panels,const double* times,double* answer){
    try {
        Verifier model(size,rows,params,A,b,r,v,logupper,modes);
        if(model.empty()){*answer=-1;return 1;}
        *answer=model.test(modes,panels,times);
        return std::isfinite(*answer)&&*answer<1?1:0;
    }catch(...){*answer=std::numeric_limits<double>::infinity();return -1;}
}

extern "C" __declspec(dllexport) int tz_direct(const double* params,int grid,int angles,int modes,
        int panels,const double* times,double* answer){
    try{
        double radialScore=INFINITY;
        if(tagearly::radial(params,42,&radialScore)==1){answer[0]=radialScore;return 1;}
        auto g=tzcache::copy(params,grid,angles);
        if(g.excluded){answer[0]=-1;return 1;}
        double imaginaryLoss=INFINITY;
        for(int pass=0;pass<2;pass++){
            Verifier prior(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                          g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
            if(prior.empty()||reflect(g,prior,imaginaryLoss,R(0,INFINITY),R(0,INFINITY),true)){answer[0]=-1;return 1;}
        }
        double firstScore=INFINITY;
        for(int pass=0;pass<2;pass++){
            std::vector<Cut> extra;
            {
                Verifier model(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                               g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),modes);
                if(model.empty()){answer[0]=-1;return 1;}
                if(pass==0||firstScore<2.){
                    R logHyp=L1(g.N*g.scale)+R(model.total(g.hyperUpper));
                    R hyp=upper(E(lo(0,logHyp)));
                    double score=model.test(modes,panels,times,imaginaryLoss,hyp,g.gamma,g.scale);
                    firstScore=std::min(firstScore,score);
                    if(std::isfinite(firstScore)&&firstScore<1){answer[0]=firstScore;return 1;}
                }
                std::vector<double> neg(g.v.size());
                for(size_t i=0;i<neg.size();i++)neg[i]=-g.v[i];
                answer[1]=-model.meanBound(neg);answer[2]=model.meanBound(g.v);
                if(pass==0){
                    for(auto& cut:model.cuts)if(!cut.row.empty())extra.push_back(std::move(cut));
                }
            }
            if(extra.empty())break;
            std::stable_sort(extra.begin(),extra.end(),[](const Cut& l,const Cut& r){return l.score<r.score;});
            if(extra.size()>20)extra.resize(20);
            for(const auto& c:extra){g.b.push_back(c.rhs);g.A.insert(g.A.end(),c.row.begin(),c.row.end());}
        }
        answer[0]=firstScore;
        return 0;
    }catch(...){answer[0]=std::numeric_limits<double>::infinity();return -1;}
}
extern "C" __declspec(dllexport) int tz_early(const double* params,int panels,double* score){
    try{return tagearly::radial(params,panels,score);}
    catch(...){*score=INFINITY;return -1;}
}

extern "C" __declspec(dllexport) int tz_domain(const double* params,int grid,int angles,
                                                int level,double* answer){
    try{
        auto g=tzcache::copy(params,grid,angles);
        if(g.excluded){answer[0]=-1;return 1;}
        double imagLoss=INFINITY;
        const int rounds=level>0?3:1;
        auto model=[&](){return Verifier(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),
                params,g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);};
        for(int j=0;j<rounds;j++){
            auto m=model();
            if(m.empty()||reflect(g,m,imagLoss,R(0,INFINITY),R(0,INFINITY),true)){
                answer[0]=-1;return 1;
            }
        }
        R maxLog,imMax;
        {
            auto m=model();if(m.empty()){answer[0]=-1;return 1;}
            std::vector<double> neg(g.v.size());
            for(size_t i=0;i<neg.size();i++)neg[i]=-g.v[i];
            answer[1]=-m.meanBound(neg);answer[2]=m.meanBound(g.v);
            if(level<2)return 0;
            maxLog=upper(R(m.total(g.refUpper))-L(1+g.N*(1-g.a)));
            imMax=rt(pos(lo(sq(g.s)-sq(g.x),(sq(g.s)-sq(1-g.a*g.x))/sq(g.a))));
        }
        if(maxLog.h<0){answer[0]=-1;return 1;}
        std::vector<double> edges={0.};
        for(double t:{.2,.55,1.1,2.,3.5,6.,10.})if(t<maxLog.h)edges.push_back(t);
        edges.push_back(maxLog.h);
        const size_t nrows=g.b.size(),sz=g.A.size();
        for(size_t j=1;j<edges.size();j++){
            const int parts=level>=3?4:1;
            for(int k=0;k<parts;k++){
                g.b.resize(nrows);g.A.resize(sz);
                R im(k?imMax.h*(double(k)/parts):0.,k+1==parts?imMax.h:imMax.h*(double(k+1)/parts));
                R lk(edges[j-1],edges[j]);bool yes=false;
                for(int pass=0;pass<2;pass++){
                    auto m=model();
                    if(m.empty()||reflect(g,m,imagLoss,lk,im,true)){yes=true;break;}
                }
                if(!yes){auto m=model();if(!m.empty())return 0;}
            }
        }
        answer[0]=-1;return 1;
    }catch(...){answer[0]=INFINITY;return -1;}
}

extern "C" __declspec(dllexport) int tz_parameters(const double* params,int grid,int angles,double* out){
    try{
        auto g=tzcache::copy(params,grid,angles);
        if(g.excluded)return 1;
        double imagLoss=INFINITY;
        {
            Verifier m(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                       g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
            if(m.empty()||reflect(g,m,imagLoss,R(0,INFINITY),R(0,INFINITY),true))return 1;
        }
        Verifier m(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                   g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
        if(m.empty())return 1;
        const R s=g.s,a=g.a*s,h=1-sq(a),H=rt(g.N*g.y),Y=g.y/sq(s);
        std::vector<double> cost(m.size),minus(m.size);
        for(int j=0;j<m.size;j+=4){
            const auto& c=m.cells[j/4];R error=sq(upper(c.r)-lower(c.r))/(4*sq(s));
            bool useChord=(2*c.r/s-1-h*sq(c.r/s)).l>0;
            double middle=(c.r.l+c.r.h)*.5;
            if(!useChord)useChord=2*middle/s.h-1-h.h*middle*middle/(s.l*s.l)>0;
            for(int p=j;p<j+4;p++){
                R r=R(g.r[p])/s,B=2*r-1-h*sq(r);
                cost[p]=pos(B+h*error).h;minus[p]=useChord?(-B).h:0.;
            }
        }
        R q(-m.meanBound(minus),m.meanBound(cost));q=q/(sq(a)*Y);
        out[0]=std::max(0.,q.l);out[1]=std::min(1.,q.h);
        if(out[0]>out[1])return 1;
        R prod=R(m.total(g.lr))-g.N*L(s);
        R d=rt(pos((Y-1)/(g.N-1)));
        if((1-d).l>0)prod=lo(prod,L1((g.N-1)*d)+(g.N-1)*L1(-d));
        out[2]=std::min(1.,E(upper(prod)).h);
        R bottom=hi(g.y/g.s,(g.y-g.ell*g.s)/(g.s-g.ell));
        double mx=g.cap.h,mn=bottom.l;std::vector<double> edges;
        for(const auto& c:m.cells)edges.push_back(c.r.h);
        std::sort(edges.begin(),edges.end());edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
        int l=0,u=static_cast<int>(edges.size());
        while(l<u){
            int i=(l+u)/2;const double cut=edges[i];
            for(int j=0;j<m.size;j++)cost[j]=m.cells[j/4].r.h>cut?1.:0.;
            if(m.total(cost)<1){mx=std::min(mx,cut);u=i;}else l=i+1;
        }
        l=0;u=static_cast<int>(edges.size());
        while(l<u){
            int i=(l+u)/2;const double cut=edges[i];
            for(int j=0;j<m.size;j++)cost[j]=m.cells[j/4].r.l>cut?-1.:0.;
            if(m.total(cost)<0){mn=std::max(mn,cut);l=i+1;}else u=i;
        }
        out[3]=std::max(0.,(R(mn)/H).l);out[4]=std::min(1.,(R(mx)/H).h);
        if(out[3]>out[4])return 1;
        for(int j=0;j<m.size;j++)minus[j]=-g.v[j];
        out[5]=(-R(m.meanBound(minus))/s).l;out[6]=(R(m.meanBound(g.v))/s).h;
        return 0;
    }catch(...){return -1;}
}

extern "C" __declspec(dllexport) int tz_integrated(const double* params,int grid,int angles,
                                                    int panels,const double* times,double* answer){
    try{
        auto g=tzcache::copy(params,grid,angles);if(g.excluded){answer[0]=-2;return 1;}
        double imagLoss=INFINITY;
        for(int round=0;round<2;round++){
            Verifier m(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                       g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
            if(m.empty()||reflect(g,m,imagLoss,R(0,INFINITY),R(0,INFINITY),true)){answer[0]=-2;return 1;}
        }
        Verifier m(static_cast<int>(g.r.size()),static_cast<int>(g.b.size()),params,
                   g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
        if(m.empty()){answer[0]=-2;return 1;}
        answer[0]=tagintegral::compare(m,panels,times,false);
        if(answer[0]>=0&&g.s.h<1)answer[0]=std::min(answer[0],tagintegral::compare(m,panels,times,true));
        return std::isfinite(answer[0])&&answer[0]<0?1:0;
    }catch(...){answer[0]=INFINITY;return -1;}
}

extern "C" __declspec(dllexport) void tz_neighbors(double x,double *p){p[0]=iv::dn(x);p[1]=iv::up(x);}

#include <complex>


// Diagnostics only. Reconstruct a particular physical probability measure
// inside the same trapezoids, independently of the proposed LP optimizers.
extern "C" __declspec(dllexport) int tz_observe(const double* params,int count,const double* re,
        const double* im,double realA,double logK,double absIm,int grid,int angles,double* out){
    std::fill(out,out+10,0.);
    try{
        tagmesh::Grid g(params,grid,angles);if(g.excluded)return 1;
        const int size=(int)g.r.size();std::vector<double> mass(size,0.);
        double h=(1-realA)*(1+realA),worst=0.,metric=0.;
        auto bound=[&](double lo,double val,double hi){
            metric=std::max(metric,std::max(lo-val,val-hi)/(1+std::abs(val)+std::abs(lo)+std::abs(hi)));
        };
        for(int i=0;i<count;i++){
            std::complex<double> q(re[i],im[i]);double r=std::abs(q),v=re[i],best=INFINITY,takeT=0,takeY=0;int pick=-1;
            for(int j=0;j<size;j+=4){
                double l=g.r[j],u=g.r[j+2];if(u<=l||r<l-1.e-8*(1+r)||r>u+1.e-8*(1+r))continue;
                double t=std::clamp((r-l)/(u-l),0.,1.);
                double low=(1-t)*g.v[j]+t*g.v[j+2],hi=(1-t)*g.v[j+1]+t*g.v[j+3];
                double y=hi>low?std::clamp((v-low)/(hi-low),0.,1.):0.;
                double delta=(std::abs((1-t)*l+t*u-r)+std::abs((1-y)*low+y*hi-v))/(1+r);
                if(delta<best){best=delta;pick=j;takeT=t;takeY=y;}
            }
            if(pick<0){out[0]=r;out[1]=v;return 2;}
            worst=std::max(worst,best);std::array<double,4> w={(1-takeT)*(1-takeY),(1-takeT)*takeY,takeT*(1-takeY),takeT*takeY};
            for(int t=0;t<4;t++)mass[pick+t]+=w[t]/count;
            auto inter=[&](const std::vector<double>& z){
                double answer=0;for(int t=0;t<4;t++)answer+=w[t]*z[pick+t];return answer;
            };
            double C=2*realA*v-1+h*r*r,ell=1/(1+realA);
            if(h>0){
                bound(inter(g.scaledLogLo),std::log1p(h*C)/h,inter(g.scaledLogHi));
                bound(inter(g.scaledRealLo),(ell+C-v)/(1+h*C),inter(g.scaledRealHi));
            }
            bound(inter(g.invLo),(1./q).real(),inter(g.invHi));
            bound(inter(g.inv2Lo),(1./(q*q)).real(),inter(g.inv2Hi));
            auto T=1./(realA+h*q);
            bound(inter(g.wl),T.real(),inter(g.wh));
            bound(inter(g.secondLo),(T*T-h*h*q*q/3.).real(),inter(g.secondHi));
            bound(inter(g.refLower),std::log(std::abs(realA+h*q)),inter(g.refUpper));
            bound(inter(g.q2lo),(q*q).real(),inter(g.q2hi));bound(inter(g.q3lo),(q*q*q).real(),inter(g.q3hi));
            bound(inter(g.w3lo),(T*T*T).real(),inter(g.w3hi));bound(0.,std::abs((q*q).imag()),inter(g.i2cap));
        }
        out[0]=worst;out[1]=metric;
        auto rows=[&](int stage){
            for(size_t j=0;j<g.b.size();j++){
                double val=0.,den=1.+std::abs(g.b[j]);for(int i=0;i<size;i++){
                    const double v=mass[i]*g.A[j*size+i];val+=v;den+=std::abs(v);
                }
                double error=(val-g.b[j])/den;
                if(error>out[2]){out[2]=error;out[3]=(double)j;out[4]=stage;out[5]=val;out[6]=g.b[j];}
            }
        };
        rows(0);double loss=INFINITY;int stages=0;
        for(int j=0;j<4;j++){
            Verifier m(size,(int)g.b.size(),params,g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
            if(m.empty())return 3+j;
            double tol=1.e-7*(1+std::abs(logK));R lk=j<2?R(0,INFINITY):R(std::max(0.,logK-tol),logK+tol);
            R range=j<2?R(0,INFINITY):R(std::max(0.,absIm-1.e-7*(1+absIm)),absIm+1.e-7*(1+absIm));
            if(reflect(g,m,loss,lk,range,true))return 10+j;
            rows(j+1);stages++;
        }
        out[7]=(double)g.b.size();out[8]=(double)size;out[9]=stages;
        return 0;
    }catch(...){return -1;}
}

#include "tag_right_contact.hpp"
