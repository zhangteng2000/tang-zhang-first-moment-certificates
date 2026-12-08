#pragma once
// The Poisson lifts of the unmarked roots are probability measures on the circle.
// For T=Re(e^{it}) their first two real moments are known from critical points.
struct SourceMeasure {
    R trace;
    std::vector<double> low,high;
    static R choiceRange(R value,double low,double high){
        return R(std::max(value.l,low),std::min(value.h,high));
    }
    static R realMobius(R a,R t){
        R denominator=sq(1-a)+2*a*(1-t);
        return 1-sq(1-a)*(1+t)/denominator;
    }
    SourceMeasure(tagmesh::Grid& g,Verifier& m){
        const R N=g.N,n=N+1,a=g.a,h=g.h;
        if(N.l<=2||a.l<0||a.h>=1){
            trace=R(-1,1);low.assign(g.r.size(),-1);high.assign(g.r.size(),1);return;
        }
        auto mean=[&](const std::vector<double>& lows,const std::vector<double>& highs){
            std::vector<double> negative(lows.size());
            for(size_t i=0;i<lows.size();i++)negative[i]=-lows[i];
            return R(-m.meanBound(negative),m.meanBound(highs));
        };
        const double distance=(1+a).h;
        R j1=choiceRange(mean(g.invLo,g.invHi),-distance,distance);
        const double d2=sq(R(distance)).h;
        R j2=choiceRange(mean(g.inv2Lo,g.inv2Hi),-d2,d2);
        R contact=1-2/N;
        R c=choiceRange(a-n*j1/N,-contact.h,contact.h);
        if(j1.l>j1.h||j2.l>j2.h||c.l>c.h){trace=R(1,-1);return;}
        R maxIm2=sq(N/n)*pos(sq(contact)-sq(c));
        R meanSquared=sq(j1)-R(0,maxIm2.h);
        R second=(1+sq(a)-2*a*n*j1/N+n*j2/(N-1)-n*meanSquared/(N*(N-1)))/2;
        second=choiceRange(second,std::max(0.,sq(c).l),1.);
        if(second.l>second.h){trace=R(1,-1);return;}
        double cm=(c.l+c.h)*.5,vm=(second.l+second.h)*.5;
        // Any anchor gives a rigorous quadratic. The two estimates below
        // choose the sharp anchors when the estimated moments are exact.
        auto fit=[&](bool isLower,std::vector<double>& row){
            double raw=isLower?(cm-vm)/std::max(.0001,1-cm):(vm+cm)/std::max(.0001,1+cm);
            R t(std::clamp(raw,-.9995,.9995)),D=sq(1-a)+2*a*(1-t);
            R value=realMobius(a,t),slope=-sq(h)/sq(D);
            R quad=-2*a*(isLower?sq(1+a):sq(1-a))/sq(D);
            R linear=slope-2*quad*t;
            R constant=value-slope*t+quad*sq(t)+linear*a
                       +quad*((1+sq(a))/2-n*meanSquared/(2*N*(N-1)));
            R coeff1=-(linear+quad*a)*n/N,coeff2=quad*n/(2*(N-1));
            row.reserve(g.r.size());
            for(size_t i=0;i<g.r.size();i++){
                R val=constant+coeff1*R(g.invLo[i],g.invHi[i])
                              +coeff2*R(g.inv2Lo[i],g.inv2Hi[i]);
                row.push_back(isLower?val.l:val.h);
            }
        };
        fit(true,low);fit(false,high);
        trace=mean(low,high);
        R rem=choiceRange(N*c/(N-2),-1.,1.);
        if(rem.l>rem.h){trace=R(1,-1);return;}
        R contactUpper=(2*realMobius(a,0)+(N-2)*realMobius(upper(a),lower(rem)))/N;
        trace=choiceRange(trace,std::max(-1.,-c.h),std::min(1.,contactUpper.h));
    }
    void append(tagmesh::Grid& g,R alpha,R src){
        R a=g.a,h=g.h;
        for(int j=0;j<4;j++){
            R rhs=j<2?alpha:(j==2?a+src:-a+src);
            g.b.push_back(rhs.h);
            for(size_t i=0;i<g.r.size();i++){
                R w(g.wl[i],g.wh[i]),v(g.v[i]);
                R lhs=j==0?R(low[i])-w:j==1?w-R(high[i]):
                      j==2?R(low[i])-h*v/2:h*v/2-R(high[i]);
                g.A.push_back(lhs.l);
            }
        }
    }
};
