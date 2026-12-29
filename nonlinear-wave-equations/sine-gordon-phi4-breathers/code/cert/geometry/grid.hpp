#pragma once
#include "shoot.hpp"
using Z=Acb;
Z pad(Z x,A e){return Z(inflate(x.re(),e),inflate(x.im(),e));}
struct Disk {
    Z x,q,v;
    A B,M;
    Disk(Z r,Z y,Z t):x(r),q(y),v(t){
        bool first=acb_is_zero(x.v);
        B=first?A(1)/16:A(1)/2;
        for(int i=0;i<60;++i){
            M=upper((abs(q)+B*abs(v)+A("0.001"))*A("1.02"));
            A g=first?A(0):B/abs(x);
            if(g+B*B*(1+g)*(1+M*M)/2<1)return;
            B=B/2;
        }
        throw std::domain_error("disk majorant");
    }
    Disk move(Z h,int n=76)const{
        bool first=acb_is_zero(x.v);
        Z inv=first?Z(0):Z(1)/x;
        std::vector<Z> t(n+1),sq(n);
        t[0]=q;t[1]=v;Z last;
        for(int i=0;i<n-1;++i){
            Z cub;
            for(int j=0;j<=i;++j)acb_addmul(sq[i].v,t[j].v,t[i-j].v,precision);
            for(int j=0;j<=i;++j)acb_addmul(cub.v,t[j].v,sq[i-j].v,precision);
            Z f=t[i]-cub;
            t[i+2]=first?f/((i+2)*(i+3)):(f+inv*last)/((i+1)*(i+2))-t[i+1]*inv;
            last=f;
        }
        Z u=t[n],d;
        for(int i=n-1;i>=0;--i){d=d*h+u;u=u*h+t[i];}
        A a=upper(abs(h)/B);
        require(a<1 && a>0,"step");
        A err=M*power(a,n+1)/(1-a);
        return Disk(x+h,pad(u,err),pad(d,err*(n+1/(1-a))/abs(h)));
    }
};
std::vector<std::pair<A,A>> columns(){
    std::vector<std::pair<A,A>> a;
    auto put=[&](A x,A y,int n){
        for(int j=0;j<n;++j)a.emplace_back(x+(y-x)*j/n,(y-x)/n);
    };
    A b=A(1)/65536;
    put(0,b,32);
    for(;b<A(1)/8;b=2*b)put(b,2*b,32);
    put(A(1)/8,A(1)/2,96);put(A(1)/2,2,96);put(2,16,224);
    a.emplace_back(16,A(1)/16);
    return a;
}
std::string grid(int k,int col,A x,A dx){
    A ratio=0,sup=0,deriv=0;
    auto record=[&](const Disk& disk,A a){
        require(a<A("0.95"),"rectangle");
        A value=disk.M/(1-a),slope=disk.M/(disk.B*power(1-a,2));
        require(value<A("1e7") && slope<A("1e14"),"strip sup and derivative");
        ratio=maxa(ratio,a);sup=maxa(sup,value);deriv=maxa(deriv,slope);
    };
    Disk w(0,shot(k),0);
    require(w.B>A(1)/20 && w.M<16,"origin");
    if(x<A(1)/64){
        A a=sqrt(A(2))/64/w.B;
        require(x+dx/2<A(1)/64 && a<1 && w.M/(1-a)<A("1e7")
                && w.M/(w.B*power(1-a,2))<A("1e14"),"lower-left origin box");
        record(w,a);
        w=w.move(Z(x,A(1)/64),164);
    }
    else{
        w=w.move(A(1)/64);
        while(w.x.re()<x){
            A step=w.B/4;
            if(w.x.re()+step>x)step=x-w.x.re();
            w=w.move(step);
        }
    }
    A y=top(k);
    if(x<A(1)/65536)y=y-A(1)/65536;
    for(int i=0;i<2000;++i){
        if(w.x.im()>y){
            std::ostringstream out;
            out<<"column\t"<<k<<'\t'<<col<<'\t'<<x.canonical(21)<<'\t'<<dx.canonical(21)
               <<'\t'<<i<<'\t'<<w.x.im().canonical(16)<<'\t'<<ratio.canonical(12)
               <<'\t'<<sup.canonical(9)<<'\t'<<deriv.canonical(6)<<"\n";
            return out.str();
        }
        A h=w.B/4;
        A a=sqrt(dx*dx/4+h*h)/w.B;
        record(w,a);
        w=w.move(Z(0,h));
    }
    throw std::domain_error("vertical range");
}
void strip(int id,int shards){
    Precision work(256);
    auto a=columns();int count=2*int(a.size());
    auto n=(count-1-id)/shards+1;
    auto rows=parallel_for_deterministic(n,2,[&](size_t j){
        int idx=id+int(j)*shards;
        int k=idx>=int(a.size());int i=idx%int(a.size());
        try{return grid(k,i,a[i].first,a[i].second);}
        catch(const std::exception& e){throw std::domain_error(std::to_string(k)+" "+std::to_string(i)+" "+e.what());}
    });
    std::cout<<"grid "<<id<<" stride="<<shards<<" columns="<<n<<"/"<<count<<" Q<1e7 dQ<1e14\n";
    for(const auto& row:rows)std::cout<<row;
}
