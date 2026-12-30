#include "angular.hpp"
Vec conv(const Vec& a,const Vec& b){
    Vec c(a.size());
    for(size_t i=0;i<c.size();i++)for(size_t j=0;j<=i;j++)c[i]+=a[j]*b[i-j];
    return c;
}
// Contract at the background. The independent single electric solve must
// have only U, A and C; reduce K0/N0 analytically to 1-z^2.
Vec contract(const map<int,const Mode*>& sources,int target,const Mode& test,int W,int count){
    int nodes=W/2+5;
    Vec result(count),high(count);
    for(int t=2;t<nodes+2;t++){
        int y=t*t;
        Geometry g((target+1)*count,t);g.bg(count);
        for(auto& [m,a]:sources)a->fill(g,m,count,t);
        Vec f[K0];for(auto& u:f)u.resize(count);
        Vec vol(count),ang(count),dil(count),stretch(count),expn(count);
        for(int n=0;n<count;n++){
            g.evaluate(target,n,count);
            for(size_t j=0;j<test.basis.size();j++){
                auto [i,l,r]=test.basis[j];
                if(!test.odd&&i>C)assert(test.rows[n][j].v>=3);
                f[i][n]+=test.rows[n][j]*power(t,l+r);
            }
            auto e=[&](int i,int offset=0)->Q{return n<offset?0:g.data[g.out[i]][target*count+n-offset];};
            stretch[n]=g.data[g.f[K0].v.id][n];expn[n]=g.data[g.exp0.id][n];
            if(test.odd){
                vol[n]=e(8)-e(8,2);
                ang[n]=(2-y)*e(10)-y*e(9);dil[n]=(2-y)*e(9)-y*e(10);
            }else{
                vol[n]=e(0)-e(0,2);ang[n]=2*(2-y)*e(4)-y*(e(3)+e(5));
                for(int d=0;d<=n;d++){
                    ang[n]+=stretch[d]*h*e(6,d);dil[n]+=stretch[d]*2*k*e(7,d);
                }
            }
        }
        Vec value(count);
        if(test.odd){
            Vec a=conv(vol,f[V]),b=conv(ang,f[B]),c=conv(dil,f[D]);
            for(int i=0;i<count;i++)value[i]=-a[i]-b[i]-c[i];
            value=conv(value,expn);
        }else{
            for(int i=0;i<count;i++)for(int j=0;j<=i;j++){
                int d=i-j;
                value[i]+=dil[j]*f[U][d]+(ang[j]-vol[j])*f[A][d]+((h+2)*vol[j]+h*ang[j])*f[C][d]/2;
            }
        }
        // Lagrange cardinal polynomial integrated against the beta measure.
        Vec p={1};
        for(int u=2;u<nodes+2;u++)if(u!=t){
            Vec b(p.size()+1);
            for(size_t j=0;j<p.size();j++){Q c=p[j]/(y-u*u);b[j]+= -c*(u*u);b[j+1]+=c;}
            p=std::move(b);
        }
        Q weight;for(int j=0;j<nodes;j++)weight+=p[j]*moment(j);
        for(int n=0;n<count;n++){
            result[n]+=weight*value[n];high[n]+=p.back()*value[n];
        }
    }
    for(auto& u:high)assert(u.v>=2);
    return result;
}
