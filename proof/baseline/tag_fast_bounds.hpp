#pragma once
// Included inside iv after MPFR's directed one-point evaluator is available.
// Table nodes are dyadic, and MPFR encloses every table entry independently.
struct FastTables {
    R lg[1025],ex[6145],logtwo;
    FastTables() {
        for(int i=0;i<=1024;i++) {
            double v=1+std::ldexp(double(i),-10);
            lg[i]=R(one(v,3,2),one(v,2,2));
        }
        logtwo=lg[1024];
        for(int i=-3072;i<=3072;i++) {
            double v=std::ldexp(double(i),-6);
            ex[i+3072]=R(one(v,3,0),one(v,2,0));
        }
    }
};
inline const FastTables& tables(){static const FastTables fit;return fit;}
inline R smallLog(double v) {
    // |v| <= 1/64. In log(1+v)/v the nine-term tail is bounded by
    // |v|^9/[10(1-|v|)] < 2^-56. The Horner evaluation and
    // coefficient rounding contribute less than 2^-48.
    double p=1.+v*(-.5+v*(1./3.+v*(-.25+v*(.2+v*(-1./6.+v*(1./7.+v*(-.125+v/9.)))))));
    return R(v)*R(dn(p-0x1p-47),up(p+0x1p-47));
}
inline R fastLog(double v) {
    if(!(v>0.)||!std::isfinite(v))return R(one(v,3,2),one(v,2,2));
    if(v>=.984375&&v<=1.015625)return smallLog(v-1.);
    int k;double m=2*std::frexp(v,&k);k--;
    int j=static_cast<int>((m-1.)*1024.);
    double c=1.+std::ldexp(double(j),-10);
    // The subtraction is exact by Sterbenz. Round the division both ways.
    double t=(m-c)/c;
    R d(smallLog(dn(t)).l,smallLog(up(t)).h);
    return R(k)*tables().logtwo+tables().lg[j]+d;
}
inline R fastLogOne(double v) {
    if(std::abs(v)<=.015625)return smallLog(v);
    if(v<=-1.||!std::isfinite(v))return R(one(v,3,1),one(v,2,1));
    double w=1.+v;
    if(dn(w)<=0)return R(one(v,3,1),one(v,2,1));
    return R(fastLog(dn(w)).l,fastLog(up(w)).h);
}
inline R fastExp(double v) {
    if(v< -48.||v>48.||!std::isfinite(v))return R(one(v,3,0),one(v,2,0));
    int j=static_cast<int>(std::floor(v*64.));
    double t=v-std::ldexp(double(j),-6);
    // At the negative interval next to 0 this difference can round.
    // Its error is <= 2^-58. The degree-six Taylor remainder is
    // <= exp(1/64)*(1/64)^7/7! < 2^-53.
    double p=1.+t*(1.+t*(.5+t*(1./6.+t*(1./24.+t*(1./120.+t/720.)))));
    return tables().ex[j+3072]*R(dn(p-0x1p-47),up(p+0x1p-47));
}
inline R E(R x){return R(fastExp(x.l).l,fastExp(x.h).h);}
inline R L1(R x){return R(fastLogOne(x.l).l,fastLogOne(x.h).h);}
inline R L(R x){return R(fastLog(x.l).l,fastLog(x.h).h);}
