#pragma once
// Coefficients of (1+l*z)^u (1+b*z)^v up to a requested order.
// Multiplying its log derivative by (1+l*z)(1+b*z) gives the recursion.
static vector<R> beginning(int u,R l,int v,R b,int stop) {
    vector<R> c(stop+1);c[0]=1;
    R lb=l*b;
    for(int j=0;j<stop;j++) {
        R value=((u-j)*l+(v-j)*b)*c[j];
        if(j) value=value+(u+v-j+1)*lb*c[j-1];
        c[j+1]=pos(value/(j+1));
    }
    return c;
}
static R efficientMeanIntegral(int u,R l,int v,R b,bool pref=true) {
    int n=u+v;
    if(l.l<=0||b.l<=0)throw std::runtime_error("positive levels required");
    double lc=(l.l+l.h)*.5,bc=(b.l+b.h)*.5;
    int cut=std::max(0,std::min(n,1+int((u*lc+v*bc)/(lc+bc))));
    auto forward=beginning(u,l,v,b,cut);
    vector<R> reversed;
    R last;
    if(cut<n) {
        last=power(l,u)*power(b,v);
        reversed=beginning(u,1/l,v,1/b,n-cut-1);
    }
    R weight=pref?1/(R(n+1)*(n+2)):1/R(n+1),sum=0;
    for(int j=0;j<=n;j++) {
        R coeff=j<=cut?forward[j]:last*reversed[n-j];
        sum=sum+weight*coeff;
        if(j<n)weight=weight*(j+(pref?2:1))/(n-j);
    }
    return sum;
}
