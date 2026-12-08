#ifndef TZ_MPB
#define TZ_MPB
#include <limits>
#include "kernel_neighbors.hpp"
#include <stdexcept>
#include <mpfr.h>
namespace iv {
inline void finite_or_infinite(double v){if(std::isnan(v))throw std::domain_error("indeterminate endpoint");}
inline double dn(double x){finite_or_infinite(x);return std::nextafter(x,-std::numeric_limits<double>::infinity());}
inline double up(double x){finite_or_infinite(x);return std::nextafter(x,std::numeric_limits<double>::infinity());}
struct R {double l,h;R(double x=0):l(x),h(x){finite_or_infinite(x);}R(double a,double b):l(a),h(b){finite_or_infinite(a);finite_or_infinite(b);}};
inline R operator+(R a,R b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline R operator-(R a,R b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline R operator-(R a){return {-a.h,-a.l};}
inline R operator*(R a,R b){auto v={a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h};for(double x:v)finite_or_infinite(x);return {dn(std::min(v)),up(std::max(v))};}
inline R operator/(R a,R b){if(b.l<=0&&b.h>=0)throw std::runtime_error("zero divisor");return a*R(dn(1/b.h),up(1/b.l));}
inline R sq(R a){double x=a.l*a.l,y=a.h*a.h;return {a.l<=0&&a.h>=0?0:dn(std::min(x,y)),up(std::max(x,y))};}
inline R rt(R a){if(a.l<0)throw std::runtime_error("negative square root");return {dn(std::sqrt(a.l)),up(std::sqrt(a.h))};}
inline R lo(R a,R b){return {std::min(a.l,b.l),std::min(a.h,b.h)};}
inline R hi(R a,R b){return {std::max(a.l,b.l),std::max(a.h,b.h)};}
inline R pos(R a){return hi(0,a);}
inline R ab(R a){return {a.l<=0&&a.h>=0?0:std::min(std::abs(a.l),std::abs(a.h)),std::max(std::abs(a.l),std::abs(a.h))};}
struct MP {mpfr_t a,b;MP(){mpfr_init2(a,53);mpfr_init2(b,53);}~MP(){mpfr_clear(a);mpfr_clear(b);}};
inline double one(double x,int dir,int op){thread_local MP p;const auto rnd=static_cast<mpfr_rnd_t>(dir);mpfr_set_d(p.a,x,MPFR_RNDN);if(op==0)mpfr_exp(p.b,p.a,rnd);else if(op==1)mpfr_log1p(p.b,p.a,rnd);else mpfr_log(p.b,p.a,rnd);return mpfr_get_d(p.b,rnd);}
#ifdef TZ_FAST_FUNCTIONS
#include "tag_fast_bounds.hpp"
#else
inline R E(R x){return {one(x.l,3,0),one(x.h,2,0)};}
inline R L1(R x){return {one(x.l,3,1),one(x.h,2,1)};}
inline R L(R x){return {one(x.l,3,2),one(x.h,2,2)};}
#endif
inline R hf(R x){return pos(x-L1(x));}
inline R lower(R x){return R(x.l);}
inline R upper(R x){return R(x.h);}
}
#endif
