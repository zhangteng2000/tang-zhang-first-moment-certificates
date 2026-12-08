#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include "mpbounds.hpp"

namespace tagmesh {
using namespace iv;
struct Pair {R lower,upper;};
struct Grid {
    R N,a,s,y,x,n,h,ell,var,cap,gamma,scale;
    std::vector<double> r,v,lr,A,b,wl,wh,refUpper,refLower,hyperUpper,secondLo,secondHi;
    std::vector<double> q2lo,q2hi,q3lo,q3hi,w3lo,w3hi,i2cap;
    std::vector<double> scaledLogLo,scaledLogHi,scaledRealLo,scaledRealHi;
    std::vector<double> invLo,invHi,inv2Lo,inv2Hi;
    std::vector<std::vector<double>> rows;
    bool excluded=false;
    Grid(const double* p,int nr,int na):
        N(p[0],p[1]),a(p[2],p[3]),s(p[4],p[5]),y(p[6],p[7]),x(p[8],p[9]),
        n(N+1),h((1-a)*(1+a)),ell(1/(1+a)),var(pos(y-sq(s))) {
        cap=lo(s+rt((N-1)*var),ell+N*(s-ell));
        R dl=1-a;
        if(dl.l>0){
            R correction=((1-s)/h+(2+a)/(2*sq(1+a))+a*(1-x)/(2*h))/(1-a*x/2);
            R drift=N*(s-ell)+ell-correction;
            cap=lo(cap,drift);
        }
        R capFloor=hi(s,ell);
        if((s-ell).l>0)capFloor=hi(capFloor,(y-ell*s)/(s-ell));
        if(cap.h<capFloor.l){excluded=true;return;}
        cap.l=std::max(cap.l,capFloor.l);
        double low=ell.l,top=std::max(ell.h,cap.h);std::vector<double> edge={low,top};
        auto insert=[&](double z){if(std::isfinite(z)&&z>low&&z<top)edge.push_back(z);};
        for(int j=1;j+1<nr;j++){
            double t=static_cast<double>(j)/(nr-1);
            insert(low+(top-low)*t);insert(low*std::pow(top/low,t));
        }
        insert(1);insert(s.l);if(a.l<1)insert(1/(1-a.l));
        R excess=s-ell,total=N*excess,second=N*(var+sq(excess));
        R discriminant=2*second-sq(total);
        double smallEnd=INFINITY,largeStart=-INFINITY;
        if(discriminant.l>0&&excess.l>0){
            R difference=rt(discriminant);
            smallEnd=(ell+(total-difference)/2).h;
            largeStart=(ell+(total+difference)/2).l;
            if(smallEnd<largeStart){insert(up(smallEnd));insert(dn(largeStart));}
        }
        bool separated=smallEnd<largeStart;
        double separator=separated?smallEnd+(largeStart-smallEnd)/2:0.;
        std::sort(edge.begin(),edge.end());edge.erase(std::unique(edge.begin(),edge.end()),edge.end());
        auto logmean=[&](R c){
            return R((L1(R(N.h)*pos(c))/R(N.h)).l,(L1(R(N.l)*pos(c))/R(N.l)).h);
        };
        R db=dl*(dl+(1+a)/n)/a,B=2+db,root=rt(pos(db*(B+2)));
        R ga=2/(B+root),sc=dl+a*(db+root)/(B+root);
        gamma=ga;scale=sc;
        R sh=sc.l>0?a/(n+1/sc):a*sc/(1+n*sc);
        R raw=(1-a*x)/(h*sq(ell))-1;
        std::vector<R> rhs={s,-s,y,-y,x,-x,-logmean(h*(1-a*x/2)),-logmean(sc),
            -L(ell)-logmean(1)-logmean(pos(raw))/2,
            -L(ell)-logmean(1)-(2*L1(a)-L1(sq(a)))/N,
            (1-1/n)*h-var/((N-1)*sq(sq(cap))),
            (1-a)-(3-a)/n,1+a-(3+a)/n};
        std::vector<double> cuts;
        for(int k:{2,3,4,6,9,15,23})if(k<=N.l){
            R kth=lo(s+rt(pos((N-k)*var/k)),ell+N*(s-ell)/k);
            cuts.push_back(kth.h);rhs.push_back(R(k-1)/N);
        }
        if(separated){rhs.push_back(1/N);rhs.push_back(-1/N);}
        for(R z:rhs)b.push_back(z.h);rows.resize(rhs.size());
        for(size_t j=1;j<edge.size();j++){
            double l=edge[j-1],u=edge[j];if(l>=u)continue;
            if(separated&&l>smallEnd&&u<largeStart)continue;
            std::array<double,2> bot={-l,-u},ceil={l,u},disk={},loss={},other={};
            for(int d=0;d<2;d++){
                R z(d?u:l);
                disk[d]=((1-h*sq(z))/(2*a)).l;
                loss[d]=(z-N*(s-x)).l;
                other[d]=((N*(s-1+a*x)+1-z)/a).h;
            }
            auto sum=[](const auto& z){return z[0]+z[1];};
            if(sum(disk)>sum(bot))bot=disk;if(sum(loss)>sum(bot))bot=loss;
            if(sum(other)<sum(ceil))ceil=other;
            if(bot[0]>ceil[0]&&bot[1]>ceil[1])continue;
            for(int d=0;d<2;d++)bot[d]=std::min(bot[d],ceil[d]);
            std::array<double,2> prev=bot;
            for(int k=1;k<=na;k++){
                std::array<double,2> next=ceil;
                if(k<na)for(int d=0;d<2;d++)next[d]=bot[d]+(ceil[d]-bot[d])*(static_cast<double>(k)/na);
                const double vv[]={prev[0],next[0],prev[1],next[1]};
                R rr(l,u),vr(*std::min_element(vv,vv+4),*std::max_element(vv,vv+4));
                R error=sq(R(u)-l)/4,ri=vr/sq(rr),ii=1/sq(rr);
                R ds=hi(1,sq(a)+2*a*h*vr+sq(h)*sq(rr)),ts=a+h*vr;
                R ws=lo(1,hi(-1,ts/ds));
                R dc((ds.l+ds.h)*.5),tc((ts.l+ts.h)*.5);
                R err=ab(ds-dc)*ab(ts-tc)/(dc*lower(ds))+ab(tc)*sq(ds-dc)/(sq(dc)*lower(ds));
                R rmid((l+u)*.5),vmid((vr.l+vr.h)*.5),wmid((ws.l+ws.h)*.5);
                R Dr=rr-rmid,Dv=vr-vmid;
                R invRem=(-2*Dv*Dr+vr*(2*rr+rmid)*sq(Dr)/sq(rr))/(rmid*sq(rmid));
                R pmid((ri.l+ri.h)/2);
                R q3rem=12*vmid*sq(Dv)-6*rmid*Dv*Dr-3*vmid*sq(Dr)+4*sq(Dv)*Dv-3*Dv*sq(Dr);
                R w2cell=lo(1,hi(-1,2*sq(ts/ds)-1/ds));
                R w3cell=lo(1,hi(-1,4*sq(ws)*ws-3*ws/ds));
                R q2cell=2*sq(vr)-sq(rr),seccell=w2cell-sq(h)*q2cell/3;
                R absIm2=2*ab(vr)*rt(pos(sq(rr)-sq(vr)));
                R Cspan=pos(2*a*vr-1+h*sq(rr)),commonD=1+h*Cspan;
                R anchorC((Cspan.l+Cspan.h)*.5),hlow=lower(pos(h));
                R anchorU=hlow.l>0 ? L1(hlow*anchorC)/hlow:anchorC;
                R Uslope=1/(1+hlow*anchorC),zmax=upper(pos(h)*Cspan);
                R floorU=zmax.h>0 ? lower(L1(zmax)/zmax):R(1);
                double ll[4],hh[4],sumlo=0,sumhi=0,sl[4],su[4],sumsl=0,sumsu=0;
                for(int t=0;t<4;t++){
                    R rv(t<2?l:u),w(vv[t]);r.push_back(rv.l);v.push_back(w.l);
                    R invFirst=w/sq(rmid)-2*vmid*(rv-rmid)/(rmid*sq(rmid))+invRem;
                    invLo.push_back(invFirst.l);invHi.push_back(invFirst.h);
                    R lowInvR=1/sq(rmid)-2*(rv-rmid)/(rmid*sq(rmid));
                    R highInvR=1/sq(R(l))-(rv-l)*(R(l)+u)/(sq(R(l))*sq(R(u)));
                    R i2l=4*pmid*invFirst-2*sq(pmid)-highInvR;
                    R i2h=2*((lower(ri)+upper(ri))*invFirst-lower(ri)*upper(ri))-lowInvR;
                    inv2Lo.push_back(i2l.l);inv2Hi.push_back(i2h.h);
                    R Ck=2*a*w-1+h*sq(rv);
                    scaledLogHi.push_back((anchorU+(Ck-anchorC)*Uslope).h);
                    scaledLogLo.push_back((floorU*(Ck-h*error)).l);
                    R nk=(ell-1)+(2*a-1)*w+h*sq(rv);
                    R wr=(nk-h*R(0,error.h))/commonD;
                    scaledRealLo.push_back(wr.l);scaledRealHi.push_back(wr.h);
                    auto logbounds=[&](R b0,R b1,R b2,R floor){
                        R span=hi(b0+b1*vr+b2*sq(rr),floor),val=b0+b1*w+b2*sq(rv);
                        if(span.l<=0)throw std::runtime_error("logarithm support");
                        R anchor(std::max(0x1p-90,(span.l+span.h)*.5));
                        R upb=L(anchor)+(val-anchor)/anchor;
                        R lo0(dn(span.l*(1.-1.e-10))),hi0(up(span.h*(1.+1.e-10)));
                        R loglo=L(lo0),inc=(L(hi0)-loglo)/(hi0-lo0);
                        return Pair{loglo+inc*(val-b2*error-lo0),upb};
                    };
                    Pair logR=logbounds(0,0,1,sq(ell));lr.push_back((logR.upper/2).h);
                    Pair reflect=logbounds(sq(a),2*a*h,sq(h),1);
                    refUpper.push_back((reflect.upper/2).h);
                    refLower.push_back((reflect.lower/2).l);
                    R vd=sq(a)+2*a*h*w+sq(h)*sq(rv);
                    R aff=(a+h*w)/dc-tc*(vd-dc)/sq(dc)+tc*sq(h)*R(0,error.h)/sq(dc);
                    ll[t]=(aff-err).l;hh[t]=(aff+err).h;sumlo+=ll[t];sumhi+=hh[t];
                    R q2low=4*vmid*w-2*sq(vmid)-sq(rv);
                    R q2high=2*((lower(vr)+upper(vr))*w-lower(vr)*upper(vr))-sq(rv)+error;
                    R q2(q2low.l,std::max(q2low.l,q2high.h));
                    q2lo.push_back(q2.l);q2hi.push_back(q2.h);
                    R q3=4*sq(vmid)*vmid-3*vmid*sq(rmid)+(12*sq(vmid)-3*sq(rmid))*(w-vmid)-6*vmid*rmid*(rv-rmid)+q3rem;
                    q3lo.push_back(q3.l);q3hi.push_back(q3.h);
                    w3lo.push_back(w3cell.l);w3hi.push_back(w3cell.h);i2cap.push_back(absIm2.h);
                    R wa(ll[t],hh[t]),dlo=1/dc-(vd-dc)/sq(dc);
                    R dhi=(lower(ds)+upper(ds)-vd+sq(h)*error)/(lower(ds)*upper(ds));
                    R wr2lo=2*(2*wmid*wa-sq(wmid))-dhi,wr2hi=2*((lower(ws)+upper(ws))*wa-lower(ws)*upper(ws))-dlo;
                    R sec=R(wr2lo.l,std::max(wr2lo.l,wr2hi.h))-sq(h)*q2/3;
                    sl[t]=sec.l;su[t]=sec.h;sumsl+=sl[t];sumsu+=su[t];
                    Pair num=logbounds(1,-2*sh,sq(sh),sq(pos(1-sh*rr)));
                    Pair den=logbounds(sq(ga),2*ga*sc,sq(sc),sq((1+ga)/(1+a)));
                    hyperUpper.push_back(((num.upper-den.lower)/2).h);
                    std::vector<R> aa={rv,-rv,sq(rv)-error,-sq(rv),w,-w,-reflect.upper/2,
                        (num.lower-den.upper)/2,-logR.upper/2,-logR.upper/2,
                        -(2*a*ri-ii),-ri,ri};
                    for(double c:cuts)aa.emplace_back(l>c?1.:0.);
                    if(separated){aa.emplace_back(l>separator?1.:0.);aa.emplace_back(u<separator?0.:-1.);}
                    for(size_t k0=0;k0<aa.size();k0++)rows[k0].push_back(aa[k0].l);
                }
                for(int t=0;t<4;t++){
                    wl.push_back(sumlo>4*ws.l?ll[t]:ws.l);wh.push_back(sumhi<4*ws.h?hh[t]:ws.h);
                    secondLo.push_back(sumsl>4*seccell.l?sl[t]:seccell.l);
                    secondHi.push_back(sumsu<4*seccell.h?su[t]:seccell.h);
                }
                prev=next;
            }
        }
        if(r.empty()){excluded=true;return;}
        if(h.l>0 && (1-a*x/2).l>0){
            R c=1-a*x/2,z=upper(N*h*c);
            R phi=z.h>0?lower(L1(z)/z):R(1);
            b.push_back((-2*c*phi).h);rows.emplace_back();
            for(double v:scaledLogHi)rows.back().push_back(-v);
        }
        A.reserve(r.size()*rows.size());
        for(const auto& row:rows)A.insert(A.end(),row.begin(),row.end());
    }
};
}
