#pragma once
// At a simple unmarked boundary zero w, N+sum P_critical(w)
// equals twice N+sum_{other roots} P_root(w). The contact polygon contains 0.
namespace boundarycontact {
using namespace iv;
struct AngularTest {
    const tagmesh::Grid& g;
    Verifier& model;
    int panels,unknown=0,tests=0;
    double worst=-INFINITY;
    R lowerCos(double t){R v(t);return (1-sq(v))/(1+sq(v));}
    R lowerSin(double t){R v(t);return 2*v/(1+sq(v));}
    bool exclude(double l,double u){
        ++tests;
        R c(lowerCos(u).l,lowerCos(l).h),sn(std::max(0.,lowerSin(l).l),std::min(1.,lowerSin(u).h));
        c=R(std::max(0.,c.l),std::min(1.,c.h));
        R a=g.a,h=g.h,N=g.N,D=sq(1-a)+2*a*(1-c),k=c-a;
        if(D.h<=0)return false;
        const int nc=(int)model.cells.size(),nv=model.size;
        std::vector<double> costs(nv),cellMax(nc),angularPenalty(nv),negativePenalty(nv),angularWeight(nv);
        R dt=1-a,T(l,u),T2=sq(T),tk=1+T2,deriv=pos(1-T2)/sq(tk);
        bool half=(dt*g.cap).h<1&&dt.l>0;
        R markTerm=half?2*h/(N*(sq(dt)+T2*sq(1+a))):R(0);
        R drift=2*(g.s-1)-2*dt*g.y/(1+dt*g.cap);
        R shift=deriv*drift-markTerm;
        for(int j=0;j<nc;j++){
            R r=model.cells[j].r,v=model.cells[j].v;
            R y=rt(pos(sq(r)-sq(v)));y=R(std::max(0.,y.l),y.h);
            // The negative imaginary sign only increases the squared denominator.
            R re=1+k*v-sn*y,im=k*y+sn*v;
            R base=1+2*k*v-2*sn*y+D*sq(r);
            R radial=sq(1-rt(pos(D))*r);
            double dl=std::max({base.l,(sq(re)+sq(im)).l,radial.l,0.});
            if(dl<=0){cellMax[j]=INFINITY;continue;}
            R inv=1/R(dl);double high=-INFINITY;
            R last(0),loss(0),squareH(0);
            if(half){
                R dk=sq(1-dt*r)+2*dt*(r+v);
                dk=hi(dk,1+2*dt*v+sq(dt)*sq(r));
                dk=hi(dk,sq(pos(1-dt*r)));
                if(dk.l<=0){half=false;}
                else{
                    R U=pos((h*sq(r)+2*a*v-1)/dk),V=2*y/dk;
                    R density=1+T2*sq(U);
                    R dmod=hi(sq(1-T*V)+T2*sq(U),tk*R(dl)/dk);
                    if(dmod.l<=0){half=false;}
                    else{
                        loss=T2*sq(U-1)*(2+pos(1-T2)*U)/(sq(tk)*density);
                        last=U*pos(2*T*V-sq(T*V))/(density*dmod);
                        squareH=sq(4*T*U*rt(pos(2*r))/(dk*density*dmod));
                    }
                }
            }
            for(int k0=0;k0<4;k0++){
                int i=4*j+k0;
                R upperC=h*sq(R(g.r[i]))+2*a*R(g.v[i])-1;
                costs[i]=(upperC*upper(inv)).h;high=std::max(high,costs[i]);
                angularPenalty[i]=(last-loss).h;negativePenalty[i]=(-loss).h;angularWeight[i]=squareH.h;
            }
            cellMax[j]=high;
        }
        auto remove=[&](double cutoff,bool must){
            std::vector<double> flag(nv,0.);bool present=false;
            for(int j=0;j<nc;j++)if(cellMax[j]>=cutoff){
                present=true;std::fill(flag.begin()+4*j,flag.begin()+4*j+4,1.);
            }
            if(!present)return true;
            if(model.total(flag)>=1.)return !must;
            for(int j=0;j<nc;j++)if(cellMax[j]>=cutoff){
                std::fill(costs.begin()+4*j,costs.begin()+4*j+4,0.);
                std::fill(angularPenalty.begin()+4*j,angularPenalty.begin()+4*j+4,0.);
                std::fill(negativePenalty.begin()+4*j,negativePenalty.begin()+4*j+4,0.);
                std::fill(angularWeight.begin()+4*j,angularWeight.begin()+4*j+4,0.);
                cellMax[j]=-INFINITY;
            }
            return true;
        };
        if(!remove(INFINITY,true)){unknown++;return false;}
        double rhs=(1+2*h/(N*upper(D))).l;
        for(double threshold:{24.,7.})remove(threshold,false);
        if(half){
            if((R(model.meanBound(angularPenalty))+shift).h<0)return true;
            R e=pos(g.s-g.x),H2=pos(R(model.meanBound(angularWeight)));
            if((rt(pos(e*H2))+R(model.meanBound(negativePenalty))+shift).h<0)return true;
        }
        double bound=model.meanBound(costs);
        worst=std::max(worst,bound-rhs);
        return bound<rhs;
    }
    bool arc(double l,double u,int depth){
        if(exclude(l,u))return true;
        if(depth<=0)return false;
        double m=(l+u)*.5;return arc(l,m,depth-1)&&arc(m,u,depth-1);
    }
};
}
extern "C" __declspec(dllexport) int tz_rightcontact(const double* params,int grid,int angles,
        int panels,int depth,int reflection,double* out){
    std::fill(out,out+6,0.);
    try{
        tagmesh::Grid g(params,grid,angles);if(g.excluded)return 1;
        double loss=INFINITY;
        for(int k=0;k<reflection;k++){
            Verifier m((int)g.r.size(),(int)g.b.size(),params,g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
            if(m.empty()||reflect(g,m,loss,R(0,INFINITY),R(0,INFINITY),true))return 1;
        }
        Verifier m((int)g.r.size(),(int)g.b.size(),params,g.A.data(),g.b.data(),g.r.data(),g.v.data(),g.lr.data(),0);
        if(m.empty())return 1;
        boundarycontact::AngularTest solver{g,m,panels};
        bool proved=true;
        for(int j=0;j<panels;j++){
            double l=static_cast<double>(j)/panels,u=static_cast<double>(j+1)/panels;
            if(!solver.arc(l,u,depth)){out[3]=l;out[4]=u;proved=false;break;}
        }
        out[0]=solver.tests;out[1]=solver.unknown;out[2]=solver.worst;out[5]=g.r.size();
        return proved?1:0;
    }catch(...){return -1;}
}
