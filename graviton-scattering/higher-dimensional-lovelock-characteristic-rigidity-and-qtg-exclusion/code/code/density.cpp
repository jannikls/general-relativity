// Second construction by four-corner differences of scalar actions.
// All tensors dense, lower indices. Compile without NDEBUG, use -ftrapv.
#include <iostream>
#include <cassert>
#include "cases.hpp"
#ifdef NDEBUG
#error "The dense comparison requires enabled assertions"
#endif
#include <string>
#include <vector>
#include <array>
#include <algorithm>
using Z=long long;
constexpr int M=7;
int D;
#define FOR(i) for(int i=0;i<D;++i)
#define FOUR FOR(a) FOR(b) FOR(c) FOR(d)
int s(int i){return i?1:-1;}
struct Tensor { Z w[M][M][M][M]{}; };
using V=std::array<Z,M>;
using Id=std::pair<int,int>;
struct Poly {Z z,t,u,l;};
Poly scalar(const Tensor &x){
    auto &R=x.w;
    Z r[M][M]{},sc=0;
    FOR(a) FOR(b) FOR(c) r[a][b]+=s(c)*R[c][a][c][b];
    FOR(a)sc+=s(a)*r[a][a];
    Z rr=0,rrr=0,I=0,J=0,K=0,L=0,r2=0;
    FOR(a)FOR(b){
        rr+=s(a)*s(b)*r[a][b]*r[a][b];
        FOR(c)rrr+=s(a)*s(b)*s(c)*r[a][b]*r[b][c]*r[c][a];
    }
    FOUR{
        Z v=R[a][b][c][d];
        if(!v)continue;
        assert(v>=-128 && v<=128);
        v*=s(a)*s(b)*s(c)*s(d);
        r2+=v*R[a][b][c][d]; K+=v*r[a][c]*r[b][d];
        FOR(e){
            L+=v*s(e)*r[a][e]*R[e][b][c][d];
            FOR(f){
                I+=v*s(e)*s(f)*R[c][d][e][f]*R[e][f][a][b];
                J+=v*s(e)*s(f)*R[b][e][d][f]*R[e][a][f][c];
            }
        }
    }
    Z z=8*(2*D-3)*(D-4)*J+3*(3*D-8)*sc*r2-24*(D-2)*L+
        24*D*K+48*(D-2)*rrr-12*(3*D-4)*sc*rr+3*D*sc*sc*sc;
    Z l=4*I-8*J-24*L+3*sc*r2+24*K+16*rrr-12*rr*sc+sc*sc*sc;
    return {z,2*I-12*L+3*sc*r2,8*J-24*K+3*sc*r2,l};
}
Poly diff(const Tensor& W,const Tensor& X,const Tensor& Y){
    Poly h{};
    for(int u:{1,-1})for(int v:{1,-1}){
        Tensor a0;
        FOUR a0.w[a][b][c][d]=W.w[a][b][c][d]+u*X.w[a][b][c][d]+v*Y.w[a][b][c][d];
        auto g=scalar(a0);
        h.z+=u*v*g.z;h.t+=u*v*g.t;h.u+=u*v*g.u;h.l+=u*v*g.l;
    }
    assert(!(h.z%4||h.t%4||h.u%4||h.l%4));
    return {h.z/4,h.t/4,h.u/4,h.l/4};
}
Tensor vary(Id ij,V k,int c0){
    auto h=[&](int a,int b){return ij==Id{std::min(a,b),std::max(a,b)};};
    auto p=[&](int a,int b){return c0<0?k[a]*k[b]:(a==c0)*k[b]+(b==c0)*k[a];};
    Tensor R;
    FOUR R.w[a][b][c][d]=h(a,d)*p(b,c)+h(b,c)*p(a,d)-h(a,c)*p(b,d)-h(b,d)*p(a,c);
    return R;
}
Tensor wave(int z,int c0,int seed){
    int d0=D-2;
    Z t[M][M][M]{};
    int pos=0;
    for(int i=0;i<d0;++i)for(int j=i;j<d0;++j)for(int k=j;k<d0;++k)if(i!=k){
        int v=((pos+2)*(pos+2)*(seed+3)+7*(pos+3)+seed*seed)%17-8;
        t[i][j][k]=t[i][k][j]=t[j][i][k]=t[j][k][i]=t[k][i][j]=t[k][j][i]=v;
        ++pos;
    }
    for(int i=0;i<d0;++i)for(int j=0;j<d0;++j)if(i!=j)t[i][i][i]-=t[j][j][i];
    auto idx=[&](int i){return i-1-(i>z);};
    auto l=[&](int i){return (i==z)-(i==0);};
    auto m=[&](int i,int j)->Z{
        if(l(i)||l(j))return 0;
        if(c0<0)return i!=j?0:(idx(i)==d0-1?-d0*(d0-1)/2:idx(i)+1);
        if(l(c0))return 0;
        return t[idx(i)][idx(j)][idx(c0)];
    };
    Tensor W;
    FOUR W.w[a][b][c][d]= -l(a)*l(c)*m(b,d)+l(a)*l(d)*m(b,c)+l(b)*l(c)*m(a,d)-l(b)*l(d)*m(a,c);
    return W;
}
int main(){
    std::string name;
    int n,m,k,count=0;
    int records=0;
    while(std::cin>>name){
        if(!(std::cin>>n>>m>>k>>D) || !valid_case(name,n,m,k,D)) return 2;
        ++records;
        Z A[21][21],B[21][21];
        for(auto X:{A,B})for(int i=0;i<n;++i)for(int j=0;j<n;++j)std::cin>>X[i][j];
        std::string c;
        for(int i=0;i<m;++i)std::cin>>c;
        assert(std::cin);
        auto tag=name.substr(2);
        bool frozen=tag=="Z_one",two=tag=="two_tilt";
        if(!frozen&&!two&&tag!="one_tilt"&&tag!="one_rest")continue;
        V p{1};
        if(two||tag=="one_tilt")p={3,1,0,1};
        std::vector<Id> basis;
        for(int i=1;i<D;++i)for(int j=i;j<D;++j)basis.push_back({i,j});
        assert(int(basis.size())==n);
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            auto R=vary(basis[j],p,-1);
            auto [u,v]=basis[i];
            Z ric=0,sc=0;
            FOR(b){
                ric+=s(b)*R.w[b][u][b][v];
                FOR(a)sc+=s(a)*s(b)*R.w[b][a][b][a];
            }
            assert(2*A[i][j]==(u==v?sc-2*ric:-4*ric));
            if(frozen){
                auto q=diff(wave(D-1,-1,0),vary(basis[i],p,-1),R);
                assert(q.z==B[i][j] && !q.t && !q.u && !q.l);
            }else{
                Z t1=0,t2=0,l=0;
                FOR(r){
                    auto W=wave(D-1,r,0);
                    if(two){
                        auto Y=wave(1,r,1);
                        FOUR W.w[a][b][c][d]+=Y.w[a][b][c][d];
                    }
                    auto q=diff(W,vary(basis[i],p,r),R);
                    t1+=q.t;t2+=q.u;l+=q.l;
                }
                assert(t1==4*B[i][j] && t2==8*B[i][j] && !l);
            }
        }
        ++count;
        std::cout<<name<<" dense action A and B agree, "<<n*n<<" entries each\n";
    }
    if(std::cin.bad() || !std::cin.eof() || records!=45 || count!=14) return 3;
    std::cout<<"PASS 14 direct action comparisons\n";
}
