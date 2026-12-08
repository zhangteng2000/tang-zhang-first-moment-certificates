#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

// Floating-point proposals only. The calling verifier accepts a result solely
// after enclosing the original dual inequalities with directed arithmetic.
namespace taglp {
struct Simplex {
    int m,n,rows,cols;
    std::vector<double> tab,scale;
    std::vector<int> basic,nonbasic;
    bool usable=false;
    double* row(int i){return tab.data()+static_cast<size_t>(i)*cols;}

    Simplex(int count,int variables,const double* a,const double* rhs,
            double keep=1,bool slack=false,bool removed=false):
            m(count+(removed?4:2)),n(variables*(removed?2:1)+(slack?1:0)),
            rows(m+2),cols(n+2),tab(static_cast<size_t>(rows)*cols),
            scale(count,1),basic(m),nonbasic(n+1) {
        for(int i=0;i<count;i++){
            const double* src=a+static_cast<size_t>(i)*variables;
            double magnitude=std::max(1.,std::abs(rhs[i]));
            for(int j=0;j<variables;j++)magnitude=std::max(magnitude,std::abs(src[j]));
            scale[i]=1/magnitude;
            for(int j=0;j<variables;j++){
                row(i)[j]=src[j]*scale[i];
                if(removed)row(i)[variables+j]=row(i)[j];
            }
            if(slack)row(i)[n-1]=-std::max(1.,std::abs(rhs[i]))*scale[i];
            row(i)[n+1]=rhs[i]*scale[i];
        }
        for(int block=0;block<(removed?2:1);block++){
            const double mass=block?1-keep:keep;
            for(int sign=0;sign<2;sign++){
                int index=count+2*block+sign;double d=sign?-1.:1.;
                for(int j=0;j<variables;j++)row(index)[block*variables+j]=d;
                row(index)[n+1]=d*mass;
            }
        }
        int r=0;
        for(int i=0;i<m;i++){
            basic[i]=n+i;row(i)[n]=-1;
            if(row(i)[n+1]<row(r)[n+1])r=i;
        }
        for(int j=0;j<n;j++)nonbasic[j]=j;
        nonbasic[n]=-1;row(m+1)[n]=1;
        if(row(r)[n+1]<-1.e-9){
            pivot(r,n);
            if(!optimize(m+1)||row(m+1)[n+1]<-1.e-7)return;
            for(int i=0;i<m;i++)if(basic[i]==-1){
                int j0=-1;double largest=1.e-10;
                for(int j=0;j<=n;j++)if(std::abs(row(i)[j])>largest){largest=std::abs(row(i)[j]);j0=j;}
                if(j0>=0)pivot(i,j0);
            }
        }
        usable=true;
    }

    void pivot(int i,int j){
        double* p=row(i);const double inv=1/p[j];
        for(int k=0;k<rows;k++)if(k!=i){
            double* d=row(k);double f=d[j]*inv;
            if(f==0)continue;
            for(int l=0;l<cols;l++)d[l]-=p[l]*f;
            d[j]=-f;
        }
        for(int l=0;l<cols;l++)p[l]*=inv;
        p[j]=inv;std::swap(basic[i],nonbasic[j]);
    }

    bool optimize(int of){
        const int limit=1600;
        for(int it=0;it<limit;it++){
            int s=-1;double best=-1.e-9;double* target=row(of);
            for(int j=0;j<=n;j++){
                if(of==m&&nonbasic[j]<0)continue;
                if(target[j]<best){best=target[j];s=j;}
            }
            if(s<0)return true;
            int r=-1;double ratio=0;
            for(int i=0;i<m;i++)if(row(i)[s]>1.e-9){
                double test=row(i)[n+1]/row(i)[s];
                if(r<0||test<ratio-1.e-11||(std::abs(test-ratio)<1.e-11&&basic[i]<basic[r])){r=i;ratio=test;}
            }
            if(r<0)return false;
            pivot(r,s);
        }
        return false;
    }

    std::vector<double> dual(const std::vector<double>& cost){
        std::vector<double> y(scale.size());if(!usable)return y;
        double* target=row(m);std::fill(target,target+cols,0.);
        auto coefficient=[&](int j){return j>=0&&j<static_cast<int>(cost.size())?cost[j]:0.;};
        for(int j=0;j<=n;j++)target[j]=-coefficient(nonbasic[j]);
        for(int i=0;i<m;i++){
            double gain=coefficient(basic[i]);if(gain==0)continue;
            double* p=row(i);for(int j=0;j<cols;j++)target[j]+=gain*p[j];
        }
        optimize(m);
        for(int j=0;j<=n;j++){
            int i=nonbasic[j]-n;
            if(i>=0&&i<static_cast<int>(scale.size())){
                double val=target[j]*scale[i];
                if(std::isfinite(val)&&val>0&&val<1.e16)y[i]=val;
            }
        }
        return y;
    }
};
}
