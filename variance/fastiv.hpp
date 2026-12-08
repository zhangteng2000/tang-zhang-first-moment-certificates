#ifndef TZ_SUBQUADRATIC_PORTABLE_INTERVAL
#define TZ_SUBQUADRATIC_PORTABLE_INTERVAL
#include "../proof/baseline/mpbounds.hpp"
namespace iv {
inline R powi(R x,int n) {
    if(n==0) return R(1);
    if(n==1) return x;
    R w=sq(powi(x,n/2));
    return n%2 ? x*w : w;
}
inline R nonnegative_root(R x) {
    R p=pos(x);
    R w=rt(p);
    return R(std::max(0.,w.l),w.h);
}
}
#define rt nonnegative_root
#endif
