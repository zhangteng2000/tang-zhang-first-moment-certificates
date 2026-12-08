#include <algorithm>
#include <cmath>
#include <limits>
#include "two_phase.hpp"
extern "C" __declspec(dllexport) int tz_peak(int N,double al,double ah,double sl,double sh,
        double yl,double yh,double xl,double xh,int p,int q,int angles,int panels){
    try{
        return peakphase::sweep(N,{al,ah},{sl,sh},{yl,yh},{xl,xh},p,q,angles,panels)?1:0;
    }catch(...){return -1;}
}
