#pragma once
#include <cstdint>
#include <cstring>
#include <limits>
namespace tzfloat {
inline double nextup(double x) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
    using U=std::uint64_t;
    constexpr U sign=U(1)<<63, inf=U(0x7ff0000000000000);
    U u;
    std::memcpy(&u,&x,sizeof u);
    U magnitude=u & ~sign;
    if(magnitude>inf || u==inf) return x;
    if(magnitude==0) u=1;
    else if(u & sign) --u;
    else ++u;
    std::memcpy(&x,&u,sizeof x);
    return x;
}
}
