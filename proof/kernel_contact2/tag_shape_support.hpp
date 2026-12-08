#pragma once
namespace tagshape {
using namespace iv;
inline R power(R a,int n){
    R z(1);a=pos(a);
    auto mul=[](R x,R y){return R(std::max(0.,dn(x.l*y.l)),up(x.h*y.h));};
    while(n>0){
        if(n&1)z=mul(z,a);
        n>>=1;if(n)a=mul(a,a);
    }
    return z;
}
inline double dualUpper(const std::vector<double>& objective,const std::vector<double>& A,
                        const std::vector<double>& b,const std::vector<double>& y){
    const int count=static_cast<int>(objective.size());
    std::vector<double> paid(count,0.);double base=0.;
    for(size_t k=0;k<b.size();k++)if(y[k]>0&&std::isfinite(y[k])){
        base=up(base+up(y[k]*b[k]));
        for(int j=0;j<count;j++)paid[j]=dn(paid[j]+dn(y[k]*A[k*count+j]));
    }
    double residual=-INFINITY;
    for(int j=0;j<count;j++)residual=std::max(residual,up(objective[j]-paid[j]));
    return up(base+residual);
}
template<class Model>
double support(Model& o,R scale,R mean,R Y,int panels,const double* ts,
               const std::vector<double>& weights,const std::vector<double>& lowerL,
               const std::vector<double>& upperL){
    if(mean.h>1||o.N.h>120)return INFINITY;
    R ell=lower(1/(scale*(1+o.a))),E=mean-ell,var=pos(Y-sq(mean));
    if(E.l<=0)return INFINITY;
    std::vector<double> lowerMom(3),upperMom(3),hi(o.size),neg(o.size);
    for(int k=3;k<=5;k++){
        for(int j=0;j<o.size;j+=4){
            R rr=o.cells[j/4].r/scale,c((rr.l+rr.h)*.5),slope=k*power(c,k-1),off=(k-1)*power(c,k);
            for(int i=j;i<j+4;i++){
                R r=R(o.rv[i])/scale;
                hi[i]=power(r,k).h;neg[i]=(off-slope*r).h;
            }
        }
        lowerMom[k-3]=-o.meanBound(neg);upperMom[k-3]=o.meanBound(hi);
    }
    std::vector<int> check;
    for(double time:{.12,.27,.43,.60,.78,1.}){
        int j=std::min(panels,static_cast<int>(std::lower_bound(ts,ts+panels+1,time)-ts));
        if(check.empty()||check.back()!=j)check.push_back(j);
    }
    std::vector<double> b;
    for(int i=0;i<3;i++){b.push_back(upperMom[i]);b.push_back(-lowerMom[i]);}
    for(int j:check){b.push_back(upperL[j]);b.push_back(-lowerL[j]);}
    std::vector<std::vector<double>> rows(b.size());std::vector<double> objective;
    std::vector<std::vector<R>> zero(static_cast<int>(o.N.h)+1,std::vector<R>(panels+1,R(1)));
    for(int k=1;k<=static_cast<int>(o.N.h);k++)for(int j=0;j<=panels;j++)
        zero[k][j]=zero[k-1][j]*(1+R(ts[j])*(ell-1));
    std::vector<R> values(panels+1);
    for(int n=static_cast<int>(o.N.l);n<=static_cast<int>(o.N.h);n++){
        for(int m=1;m<=n;m++){
            R ratio=R(n)/m,center=ratio*E,delta=ratio*var-ratio*(ratio-1)*sq(E);
            if(delta.h<0)continue;
            auto push=[&](int upperCount,R low,R high){
                int lowCount=m-upperCount,zeros=n-m;
                if(low.h<0||high.h<0)return;
                R rl=ell+pos(low),rh=ell+pos(high),val=0;
                for(int j=0;j<=panels;j++){
                    R t(ts[j]);
                    values[j]=zero[zeros][j]*power(1+t*(rl-1),lowCount)*power(1+t*(rh-1),upperCount);
                    val=val+R(weights[j])*values[j];
                }
                objective.push_back(val.h);
                for(int k=3;k<=5;k++){
                    R mom=(zeros*power(ell,k)+lowCount*power(rl,k)+upperCount*power(rh,k))/n;
                    rows[2*(k-3)].push_back(mom.l);rows[2*(k-3)+1].push_back(-mom.h);
                }
                for(size_t t=0;t<check.size();t++){
                    rows[6+2*t].push_back(values[check[t]].l);rows[7+2*t].push_back(-values[check[t]].h);
                }
            };
            if(delta.l<=0)push(m,center,center);
            for(int k=1;k<m;k++){
                R low=center-rt(pos(pos(delta)*R(k)/(m-k)));
                if(low.h<0)break;
                R high=center+rt(pos(pos(delta)*R(m-k)/k));
                push(k,low,high);
            }
        }
    }
    if(objective.empty())return INFINITY;
    std::vector<double> A;A.reserve(rows.size()*objective.size());
    for(const auto& row:rows)A.insert(A.end(),row.begin(),row.end());
    taglp::Simplex lp(static_cast<int>(rows.size()),static_cast<int>(objective.size()),A.data(),b.data());
    if(!lp.usable){
        taglp::Simplex slack(static_cast<int>(rows.size()),static_cast<int>(objective.size()),A.data(),b.data(),1,true);
        std::vector<double> target(objective.size()+1,0.);target.back()=-1;
        if(dualUpper(std::vector<double>(objective.size(),0.),A,b,slack.dual(target))<0)return -1.e6;
    }
    return dualUpper(objective,A,b,lp.dual(objective));
}
}
