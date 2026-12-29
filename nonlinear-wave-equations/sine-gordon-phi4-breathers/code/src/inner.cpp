// SG finite part in the coordinate v=w+mu*ell*log(w). No angular truncation.
#include "arb_core.hpp"
#include <iostream>
using namespace ball;
using A=Arb;
using V=std::vector<A>;
using Series=std::vector<V>;
constexpr int N=1100, M=200;
void accumulate(V& a,const V& b,const A& c){
    if(a.size()<b.size())a.resize(b.size());
    for(size_t j=0;j<b.size();j++)if(!arb_is_zero(b[j].v))arb_addmul(a[j].v,b[j].v,c.v,precision);
}
void mulcos(V& a,const V& b,int n,A c){
    if(b.empty())return;
    if(a.size()<b.size()+n)a.resize(b.size()+n);
    c=c/2;
    for(int j=0;j<(int)b.size();j++)if(!arb_is_zero(b[j].v)){
        arb_addmul(a[j+n].v,b[j].v,c.v,precision);
        arb_addmul(a[std::abs(j-n)].v,b[j].v,c.v,precision);
    }
}
void c2(V& a,const V& b,A s){accumulate(a,b,s/2);mulcos(a,b,2,s/2);}
void invD(Series& f){
    for(size_t j=2;j<f.size();j++)c2(f[j],f[j-2],-1);
}
A norm(const V& a){A t;for(auto& x:a)t=t+abs(x);return t;}
A dot(const Series& a,const Series& b,int n){ // twice the mean on odd rows
    A s;
    for(int i=0;i<=n;++i){
        auto& u=a[i];auto& v=b[n-i];
        int l=std::min(u.size(),v.size());
        if(l)arb_addmul(s.v,u[0].v,v[0].v,precision);
        for(int j=0;j<l;j++)if(!arb_is_zero(u[j].v))arb_addmul(s.v,u[j].v,v[j].v,precision);
    }
    return s;
}
Series dress(const Series& a,int sign,int high,A k){
    Series b(high+1);
    for(int i=0;i<=high;i++){
        if(i)mulcos(b[i],a[i-1],3,-sign*2/k);
        if(i>=2){
            mulcos(b[i],a[i-2],1,A(1)/4);
            mulcos(b[i],a[i-2],3,A(1)/8);
            mulcos(b[i],a[i-2],5,-A(1)/8);
        }
    }
    invD(b);
    for(int i=0;i<=high;i++)mulcos(b[i],a[i],3,1);
    return b;
}
void calculate(){
    Precision prec(480);
    A k=sqrt(A(8)),l=A(2)/5;
    Series one(N+5),ph(N+5),chi(N+5),rhs(N+5),a(N+5),b(N+5);
    one[0]={1};ph[2]={0,-4};invD(ph); // Phi'
    for(int i=2;i<=N+2;i+=2){
        accumulate(rhs[i],ph[i],2);
        accumulate(rhs[i],ph[i-2],-(2*i-3)*l);
    }
    // a=chi/d, b=chi/d^2, d=1+C^2/w^2. Set free coefficient to zero.
    auto update=[&](int i){
        a[i]=chi[i];if(i)c2(a[i],a[i-2],-1);
        b[i]=a[i];if(i)c2(b[i],b[i-2],-1);
    };
    A test=0,pow=1;
    for(int i=0;i<=N;i+=2){
        V t=rhs[i];
        if(i){
            c2(t,b[i-2],8);
            accumulate(t,chi[i-2],-(i-2)*(i-1));
        }
        t.resize(std::max(size_t(2),t.size()));
        t[1]=0;
        for(int j=3;j<(int)t.size();j+=2)t[j]=t[j]/(1-j*j);
        chi[i]=t;update(i);
        t=rhs[i+2];c2(t,b[i],8);
        if(i!=2)chi[i][1]=t[1]/(i*(i+1)-6);
        else require(t[1].contains_zero(),"log resonance");
        update(i);
        if(i>=2){
            if(i>2)pow=pow/((i-1)*(i-2));
            if(i<=32)test=test+norm(chi[i])*pow;
        }
    }
    require(test<10,"initial series");
    Series sinx(N+2),base(N+2),freq(N+2);
    for(int j=1;j<=N;j+=2){
        mulcos(sinx[j],b[j-1],1,4);
        if(j>=3){
            V t;c2(t,b[j-3],-1);mulcos(sinx[j],t,1,4);
            accumulate(base[j],ph[j-1],(2*j-3)*l);
            accumulate(base[j],chi[j-3],(j-3)*(2*j-3)*l);
        }
        if(j>=5)accumulate(base[j],ph[j-3],3*(j-2)*l*l);
        freq[j]=ph[j+1];
        for(int h=1;h<(int)freq[j].size();h+=2)freq[j][h]=freq[j][h]*(h*h)/j;
    }
    // Borel series of the Wronskian source at +k.
    Series jp=dress(one,1,N,k),jx=dress(chi,1,N,k),jm=dress(one,-1,M+1,k);
    A raw=0,flat=0,f=1;
    for(int j=1;j<=N;j++){
        raw=raw+f*(dot(jp,base,j)+dot(jx,sinx,j)/2);
        flat=flat+f*dot(jp,freq,j);
        f=f*k/j;
    }
    require(abs(flat)<A("1e-100"),"detuning");
    // Discontinuity after removing the factor K_mu/2.
    Series lin(M+2);
    for(int j=1;j<=M+1;j++){
        accumulate(lin[j],jm[j-1],2*l*k*k);
        if(j>=2)accumulate(lin[j],jm[j-2],l*k*(4*j-7));
        if(j>=3)accumulate(lin[j],jm[j-3],l*(j-3)*(2*j-3));
    }
    V plus(M),minus(M);
    for(int sign:{1,-1}){
        auto testj=dress(one,sign,M+1,k),cross=dress(jm,sign,M+1,k);
        f=1;
        for(int j=0;j<M;j++){
            (sign>0?plus:minus)[j]=f*(dot(testj,lin,j+1)+dot(cross,sinx,j+1));
            f=f*k/(j+1);
        }
    }
    require(abs(plus[0]-A(136)/15)<A("1e-110"),"log coefficient");
    A harmonic=0,tail=0,beta=1;
    for(int i=1;i<N;i++)harmonic=harmonic+1/A(i);
    A alternate=0;
    for(int j=0;j<M;++j){
        if(!j)tail=plus[0]*harmonic;
        else tail=tail-plus[j]*beta;
        alternate=(minus[j]-alternate)/2; // (2+s)^-1
        beta=beta*(j?j:1)/(N-j-1);
        tail=tail-alternate*beta;
    }
    require(beta<A("1e-215"),"beta moment");
    std::cout<<"G_partial "<<raw.canonical(92)<<"\nG_tail_per_res "<<tail.canonical(92)
             <<"\nlog_per_res "<<plus[0].canonical(85)<<"\nfrequency "<<flat.canonical(86)<<"\n";
}
int main(){try{calculate();flint_cleanup_master();}catch(std::exception& e){std::cerr<<e.what();return 1;}}
