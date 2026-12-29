// Remote x86 only. r Phi, spin -2, azimuth +2, Chebyshev-Lobatto collocation in C^(2).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <stdexcept>
#include <cfloat>
using R=long double; using Z=std::complex<R>; using V=std::vector<Z>;
static_assert(LDBL_MANT_DIG>=64);
const Z I(0,1);
int n,k,d;
struct Band {
    int lo=2*k+3,hi=6*k+3,w=lo+hi+1;
    V a=V(d*w);
    int first(int i)const{return std::max(i-lo,0);}
    int end(int i)const{return std::min(i+hi+1,d);}
    Z &at(int i,int j){
        if(j<first(i)||j>=end(i))throw std::runtime_error("band");
        return a[i*w+j-i+lo];
    }
    void factor(){
        for(int i=0;i<d;i++){
            if(abs(at(i,i))<1e-22L)throw std::runtime_error("pivot");
            at(i,i)=R(1)/at(i,i);
            for(int j=i+1;j<=std::min(d-1,i+lo);j++){
                Z m=at(j,i)*=at(i,i);
                if(m==Z())continue;
                for(int l=i+1;l<end(i);l++)at(j,l)-=m*at(i,l);
            }
        }
    }
    void solve(V&b){
        for(int i=0;i<d;i++){
            Z s=b[i];for(int j=first(i);j<i;j++)s-=at(i,j)*b[j];b[i]=s;
        }
        for(int i=d-1;i>=0;i--){
            Z s=b[i];for(int j=i+1;j<end(i);j++)s-=at(i,j)*b[j];b[i]=s*at(i,i);
        }
    }
};
using P=std::vector<R>;
P y(const P&v){
    P a(v.size());
    for(int i=0;i<=n+2;i++){
        a[i+1]+=v[i]*(i+1)/(2*i+4);
        if(i)a[i-1]+=v[i]*(i+3)/(2*i+4);
    }
    for(int i=0;i<=n+2;i++)a[i]=(v[i]-a[i])/2;
    return a;
}
P cheb(int j,int order){
    P b(n+5);
    auto U=[&](int i,R c){if(i>=0){b[i]+=c/(i+1);if(i>=2)b[i-2]-=c/(i+1);}};
    if(!order){U(j,j?.5L:1);U(j-2,-.5L);}
    if(order==1)U(j-1,-2*j);
    if(order==2&&j>=2)b[j-2]=8*j;
    return b;
}
R alpha(int j){return R(j*j-4)/(j*sqrtl(4*j*j-1));}
R beta(int j){return R(4)/(j*(j+1));}
void operators(Band&M,Band&G,Band&H){
    // PDE M v' = G u + H v. Fold T_{n+1},T_{n+2} at Lobatto nodes.
    for(int j=0;j<=n;j++){
        auto a=cheb(j,0),b=cheb(j,1),c=cheb(j,2);
        auto a1=y(a),a2=y(a1),b1=y(b),b2=y(b1),b3=y(b2),c2=y(y(c)),c3=y(c2),c4=y(c3);
        for(int q=0;q<k;q++)for(int l=std::max(0,q-2);l<=std::min(k-1,q+2);l++){
            int t=q+2,f=l+2;
            auto X=[](int i,int j)->R{return i==j?beta(j):abs(i-j)==1?alpha(std::max(i,j)):0;};
            R Q=(t==f);
            for(int s=std::max(2,t-1);s<=t+1;s++)Q-=X(t,s)*X(s,f);
            V m(n+3),g(n+3),h(n+3);
            int start=std::max(0,j-6);
            for(int i=start;i<=j+2;i++){
                m[i]=-Q*a[i];h[i]=4.L*I*X(t,f)*a[i];
                if(l!=q)continue;
                m[i]+=24*a[i]+8*a1[i]-16*a2[i];
                g[i]=c2[i]-2*c3[i]+c4[i]+6*b1[i]-10*b2[i]+4*b3[i]+4.L*I*(b[i]-2*b1[i]+b2[i])
                      +(6-t*(t+1))*a[i]-6*a1[i]+2*a2[i]-4.L*I*(a[i]-a1[i]);
                h[i]+=4*b[i]-4*b1[i]-10*b2[i]+8*b3[i]+6*a[i]-26*a1[i]+12*a2[i]+I*(-20*a[i]+16*a1[i]);
            }
            auto fold=[&](V&r,Band&op){
                for(int s=n+2;s>n;--s)if(r[s]!=Z()){
                    auto p=cheb(s,0),w=cheb(2*n-s,0);Z z=r[s]/p[s];
                    for(int i=s-8;i<=s;i++)r[i]+=z*(w[i]-p[i]);
                }
                for(int i=start;i<=std::min(j+2,n);i++)op.at(i*k+l,j*k+q)=r[i];
            };
            fold(m,M);fold(g,G);fold(h,H);
        }
    }
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    n=atoi(argv[1]);k=atoi(argv[2]);d=(n+1)*k;
    int rate=atoi(argv[3]),count=atoi(argv[4])*rate+35;
    Band M,G,H;
    operators(M,G,H);
    // h = reciprocal poles of the [6/6] Pade approximant divided by rate.
    std::vector<Z> hs;
    for(Z z:{Z(.047445308948037713838107638L,.084722574097167072872000757L),
             Z(.089573203698748515727807341L,.062971624731703068011517662L),
             Z(.11298148735321377043408502L,.023070678358901354658107034L)}){
        hs.push_back(z/R(rate)); hs.push_back(conj(z)/R(rate));
    }
    std::vector<Band> lu(hs.size());
    for(int t=0;t<int(hs.size());t++){
        auto& A=lu[t];Z h=hs[t];
        for(int i=0;i<d*A.w;i++)A.a[i]=M.a[i]-h*(H.a[i]+h*G.a[i]);
        A.factor();
    }
    V u(d),v(d),rhs(d);
    R pi=acosl(-1);
    int N=n*2;
    for(int s=0;s<=N;s++){
        R theta=pi*s/N,q=((1-cosl(theta))/2-.52L)/.39L;
        if(fabsl(q)>=1)continue;
        R a=.02L/N*expl(11*(1-1/(1-q*q)));
        for(int j=0;j<=n;j++)u[j*k]+=a*cosl(theta*j)/(j?1:2);
    }
    for(int step=0;step<count;step++){
        for(int l=0;l<k;l++){
            Z f=0,fy=0,fyy=0;
            for(int j=n;j>=0;j--){
                R a=j*j;Z z=u[j*k+l];
                f+=z;fy-=2*a*z;fyy+=4*a*(a-1)/3*z;
            }
            for(Z z:{f,fy,fyy})printf("%.21Le %.21Le ",z.real(),z.imag());
        }
        puts("");
        for(int t=0;t<int(hs.size());t++){
            auto&A=lu[t];Z h=hs[t];
            for(int i=0;i<d;i++){
                Z a=0,b=0;
                for(int j=A.first(i);j<A.end(i);j++){
                    int p=i*A.w+j-i+A.lo;
                    if(M.a[p]!=Z())a+=M.a[p]*v[j];
                    if(G.a[p]!=Z())b+=G.a[p]*u[j];
                }
                rhs[i]=a+h*b;
            }
            A.solve(rhs);
            for(int i=0;i<d;i++){u[i]+=2.L*h*rhs[i];v[i]=2.L*rhs[i]-v[i];}
        }
        if(!std::isfinite(std::abs(u[0]))||abs(u[0])>1e5L)throw std::runtime_error("unstable");
    }
}
