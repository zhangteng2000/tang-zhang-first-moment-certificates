#pragma once
#include <map>
namespace tagpair {
using namespace iv;
struct TPair{R c,s;};
struct TrigStore {
    mpfr_t arg,cs,sn;
    std::map<int,TPair> values;
    TrigStore(){mpfr_init2(arg,53);mpfr_init2(cs,53);mpfr_init2(sn,53);}
    ~TrigStore(){mpfr_clear(arg);mpfr_clear(cs);mpfr_clear(sn);}
    TPair get(int j){
        auto it=values.find(j);if(it!=values.end())return it->second;
        mpfr_set_d(arg,double(j)/64.,MPFR_RNDN);
        mpfr_sin_cos(sn,cs,arg,MPFR_RNDD);
        double sl=mpfr_get_d(sn,MPFR_RNDD),cl=mpfr_get_d(cs,MPFR_RNDD);
        mpfr_sin_cos(sn,cs,arg,MPFR_RNDU);
        TPair z{R(cl,mpfr_get_d(cs,MPFR_RNDU)),R(sl,mpfr_get_d(sn,MPFR_RNDU))};
        values.emplace(j,z);return z;
    }
};
inline TPair trig(R angle){
    if(!std::isfinite(angle.l)||!std::isfinite(angle.h)||angle.h-angle.l>4||std::abs(angle.l)>1.e6)
        return {R(-1,1),R(-1,1)};
    int j=static_cast<int>(std::round((angle.l+angle.h)*32.));
    thread_local TrigStore table;
    TPair z=table.get(j);R d=angle-double(j)/64.,loss=upper(sq(d)/2),pad(-loss.h,loss.h);
    return {lo(1,hi(-1,z.c-z.s*d+pad)),lo(1,hi(-1,z.s+z.c*d+pad))};
}
struct Fine {R w,A,phase;};
template<class Model,class Steps>
double compare(Model& o,const Steps& path,int panels,const double* times,R maxIm,R jbound,int bins,bool diagnostics=false){
    R N=o.N,a=o.a,x=o.x;
    if(x.l<0||a.h>.988||a.l<.2||o.y.l>8||path.size()<static_cast<size_t>(panels))return INFINITY;
    R ell=1/(1+a),neg=-1/(1-a);
    std::vector<std::pair<R,R>> options={{ell,neg},{ell,-1.35},{ell*1.13,neg},{(ell+o.s)/2,neg*.72},{ell,neg*.65}};
    std::vector<double> bounds(bins,INFINITY),cost(o.size),weight(o.size);
    std::vector<R> fineTime;const int sub=5;
    for(int j=0;j<panels;j++)for(int h=0;h<sub;h++)
        fineTime.emplace_back(h?times[j]+(times[j+1]-times[j])*(double(h)/sub):times[j]);
    fineTime.emplace_back(1.);
    int nf=static_cast<int>(fineTime.size())-1;
    for(const auto& option:options){
        R u=option.first,v=option.second;
        if((1-u*a).l<=0||u.l<=0||v.h>=0)continue;
        auto D=[&](R t){return (1-u*t)*(1-v*t);};
        std::vector<R> value(nf+1),Lz(nf+1);
        for(int j=0;j<=nf;j++){
            R t=a*fineTime[j],l=L1(-u*t),r=L1(-v*t);
            Lz[j]=(r-l)/(u-v);
            R log=N*((u*r-v*l)/(u-v)-x*Lz[j]);
            value[j]=lo(1,E(lo(0,log)));
        }
        for(size_t i=0;i<o.cells.size();i++){
            const auto& g=o.cells[i];
            R span1=sq(g.r)-2*u*g.v+sq(u),span2=sq(g.r)-2*v*g.v+sq(v);
            R aa(std::max(0x1p-75,(std::max(0.,span1.l)+std::max(0.,span1.h))*.5));
            R bb(std::max(0x1p-75,(std::max(0.,span2.l)+std::max(0.,span2.h))*.5));
            R lg=L(aa)+L(bb),s1=1/aa,s2=1/bb;
            for(int j=4*i;j<static_cast<int>(4*i+4);j++){
                R r(o.rv[j]),z(o.vv[j]);
                R d1=sq(r)-2*u*z+sq(u),d2=sq(r)-2*v*z+sq(v);
                weight[j]=E(upper((lg+(d1-aa)*s1+(d2-bb)*s2)/2)).h;
            }
        }
        for(int im=0;im<bins;im++){
            if(bounds[im]<1)continue;
            R m(im?maxIm.h*(double(im)/bins):0.,im+1==bins?maxIm.h:maxIm.h*(double(im+1)/bins));
            R wfreq=N*m;
            std::vector<R> re(nf+1),ii(nf+1);
            for(int j=nf-1;j>=0;j--){
                R t=a*(fineTime[j+1]-fineTime[j]),amp(value[j+1].l,value[j].h);
                R zz(Lz[j].l,Lz[j+1].h);TPair sc=trig(-wfreq*zz);
                re[j]=re[j+1]+t*amp*sc.c;ii[j]=ii[j+1]+t*amp*sc.s;
            }
            R J0=rt(pos(sq(re[0])+sq(ii[0])));
            if(J0.l<=jbound.h)continue;
            std::fill(cost.begin(),cost.end(),0.);
            for(int j=0;j<panels;j++){
                R t=a*R(times[j]),next=a*R(times[j+1]);
                R domain=lower(lo(D(t),D(next)));if(domain.l<=0)return INFINITY;
                R cap=upper((a-t)/domain);
                if(x.h<=u.l&&(x-u*v*t).l>0)
                    cap=lo(cap,1/(N*(x-u*v*t)));
                if((N*x+u+v-(N+2)*u*v*t).l>=0&&wfreq.l>0)
                    cap=lo(cap,2/wfreq);
                const int k=(j+1)*sub;
                if(value[k].l>0x1p-850){
                    R tail=rt(pos(sq(re[k])+sq(ii[k])))+path[j].dw*value[j*sub];
                    cap=lo(cap,tail/(domain*lower(value[k])));
                }
                double factor=(path[j].tdw*cap).h;
                for(int i=0;i<o.size;i++)cost[i]=up(cost[i]+up(factor*path[j].amp[i]));
            }
            for(int i=0;i<o.size;i++)cost[i]=up(cost[i]*weight[i]);
            R ratio=(jbound+R(o.total(cost)))/lower(J0);
            bounds[im]=std::min(bounds[im],ratio.h);
        }
        if(*std::max_element(bounds.begin(),bounds.end())<1)break;
    }
    return *std::max_element(bounds.begin(),bounds.end());
}
}
