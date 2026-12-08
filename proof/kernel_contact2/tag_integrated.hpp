#pragma once
namespace tagintegral {
using namespace iv;
template<class Model>
double compare(Model& m,int panels,const double* times,bool normalize=true,std::vector<double>* posWeights=nullptr,
               std::vector<double>* negWeights=nullptr){
    R s=normalize?m.s:R(1),mean=normalize?R(1):m.s,N=m.N,a=m.a,A=a*s,h=1-sq(A),Y=m.y/sq(s);
    if((normalize&&s.h>1)||s.l<=0||h.l<=0||N.l<2)return INFINITY;
    int size=m.size;std::vector<double> rad(size),neg(size),cost(size),negCharge(size),loL(panels+1),hiL(panels+1);
    R variance=pos(Y-sq(mean)),rho=rt(pos((N-1)*variance)),d=rt(pos(variance/(N-1)));
    for(int j=0;j<=panels;j++){
        R t(times[j]);
        if(j==0){loL[j]=hiL[j]=1;continue;}
        for(int k=0;k<size;k+=4){
            R rr=m.cells[k/4].r/s,f=1+t*(rr-1);
            R mid(std::max(0x1p-55,(f.l+f.h)*.5)),log=L(mid);
            for(int i=k;i<k+4;i++){
                R r=R(m.rv[i])/s,at=1+t*(r-1);
                rad[i]=(log+(at-mid)/mid).h;
                neg[i]=(-L1(t*(r-1))).h;
            }
        }
        double low=-m.total(neg),hi=m.total(rad);
        loL[j]=std::max(0.,E(R(low)).l);
        R var=(1+t*(mean-1+rho))*tagearly::exponentialPower(1+t*(mean-1-d),N-1);
        hiL[j]=std::min({tagearly::exponentialPower(1+t*(mean-1),N).h,E(R(hi)).h,var.h});
    }
    R sum=0;std::vector<double> shapeWeights(panels+1,0.);
    if(posWeights){posWeights->assign(panels+1,0.);negWeights->assign(panels+1,0.);}
    for(int j=0;j<panels;j++){
        R l(times[j]),u(times[j+1]),t(l.l,u.h);
        auto rawlog=m.logcost(a*t);
        for(int k=0;k<size;k+=4){
            R rr=m.cells[k/4].r/s,f=1+t*(rr-1);
            R err=sq(upper(m.cells[k/4].r)-lower(m.cells[k/4].r))/(4*sq(s));
            R den=upper(sq(f)),Da=lower(pos(2*t*(1-t)/den)),Db=lower(pos(sq(t)/den));
            double v[4],simple[4],mean=0;
            for(int i=k;i<k+4;i++){
                R r=R(m.rv[i])/s,w(m.vv[i]);
                R D=r-1+a*w,B=h*(sq(r)-err)+2*a*w-1;
                v[i-k]=(Da*D+Db*B).l;mean+=v[i-k];
                simple[i-k]=(lo(L1(l*(r-1)),L1(u*(r-1)))-R(rawlog[i])).l;
            }
            R anchor(std::clamp(mean*.25,0.,.965)),loss=-L1(-anchor)/2,slope=1/(2*(1-anchor));
            double sumR=0,sumS=0;double rem[4];
            for(int p=0;p<4;p++){
                rem[p]=(loss+slope*(R(v[p])-anchor)).l;sumR+=rem[p];sumS+=simple[p];
            }
            for(int p=0;p<4;p++)cost[k+p]=sumR<=0&&sumS<=0?0.:-(sumR>=sumS?rem[p]:simple[p]);
        }
        auto cf=m.certified(cost,m.full.dual(cost),1);
        for(int k=0;k<size;k+=4){
            R rr=m.cells[k/4].r/s,f=1+t*(rr-1);
            R rlo=lower(rr);
            R floor=lower(sq(rlo)/(1+t*(rlo-1)));
            R slope(std::clamp((rr.l+rr.h)/(f.l+f.h),0.,1.e5));
            double charge[4],least=INFINITY;
            for(int p=0;p<4;p++){
                charge[p]=(R(cf.correction[k+p])-cf.constant).l;
                least=std::min(least,charge[p]);
            }
            R loss=lower(pos(1-E(R(-std::max(0.,least)))));
            bool correlated=least>=-14;
            for(int i=k;i<k+4;i++){
                R r=R(m.rv[i])/s,aff=2*slope*r-sq(slope)*(1+t*(r-1));
                R bound=loss*aff;
                if(correlated){
                    R lc=lower(1-E(R(-charge[i-k])));
                    bound=floor*lc+loss*(aff-floor);
                }
                negCharge[i]=-bound.l;
            }
        }
        R Z=lower(pos(R(-m.total(negCharge))));
        R b=upper(N+2-Z),c=upper(N*(mean-1)-2),area=(u-l)*(b*(u+l)/2+c),positive;
        if(b.h!=0)positive=pos((sq(pos(b*u+c))-sq(pos(b*l+c)))/(2*b));
        else positive=(u-l)*pos(c);
        R negative=area-positive;
        R growth=mean.h<=1?R(1):E(pos(N*(mean-1))*(u-l));
        double low=mean.h<=1?loL[j+1]:std::min(loL[j],loL[j+1]);
        sum=sum+positive*growth*R(hiL[j])+negative*R(low);
        shapeWeights[j]=up(shapeWeights[j]+(positive*growth).h);
        shapeWeights[j+1]=up(shapeWeights[j+1]+negative.h);
        if(posWeights){(*posWeights)[j]=(positive*growth).h;(*negWeights)[j+1]=negative.h;}
    }
    R P=lo(E(R(m.total(std::vector<double>(m.lr,m.lr+size)))),E(N*L(m.s)));
    R F=lo(P,E(R(m.total(m.logcost(a)))));
    R mu=lo(m.s,rt(pos((sq(m.s)-1+2*a*m.x)/sq(a))));
    R ends=F+a*(N/(N+1))*mu*P;
    double score=(ends+sq(A)*(1+sum)-1).h;
    if(score>=0&&mean.h<=1){
        double signedUpper=tagshape::support(m,s,mean,Y,panels,times,shapeWeights,loL,hiL);
        score=std::min(score,(ends+sq(A)*(1+R(signedUpper))-1).h);
    }
    return score;
}
}
