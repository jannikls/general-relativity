// Taylor integration of the four Boyer-Lindquist Christoffel equations.
// Compile with GMP and gmpxx. No radial or polar potentials in the evolution.
#ifdef NDEBUG
#error Assertions required
#endif
#include <gmpxx.h>
#include <cassert>
#include <array>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
using R=mpf_class;
constexpr int N=48;
struct Polynomial {
    R c[N+1];
    R at(const R &h) const {
        R f=c[N];
        for(int i=N-1;i>=0;--i) f=f*h+c[i];
        return f;
    }
};
static Polynomial *pool;
static int k,next_free;
struct V {
    Polynomial *p;
    R& operator[](int i) const{return p->c[i];}
};
V tmp(){assert(next_free<260);return {&pool[next_free++]};}
V add(const V &a,const V &b){V y=tmp(); y[k]=a[k]+b[k];return y;}
V operator+(V a,V b){return add(a,b);}
V operator-(V a,V b){V y=tmp(); y[k]=a[k]-b[k];return y;}
V operator*(V a,V b){
    V y=tmp();R t=0;
    for(int j=0;j<=k;++j)t+=a[j]*b[k-j];
    y[k]=t; return y;
}
V operator/(V a,V b){
    V y=tmp();R t=a[k];
    for(int j=1;j<=k;++j)t-=b[j]*y[k-j];
    if(!sgn(b[0])) {std::cerr<<"divide "<<next_free<<" "<<k<<" "<<b.p-pool<<std::endl;abort();} y[k]=t/b[0];return y;
}
V operator*(const R& a,V b){V y=tmp();y[k]=a*b[k];return y;}
V operator+(V b,const R& a){V y=tmp();y[k]=b[k];if(k==0)y[0]+=a;return y;}
constexpr int n=12;
using Vec=std::array<V,n>;
using State=std::array<R,n>;
void rhs(const Vec& y,const R& a,const R& E,const R& L){
    next_free=n;
    auto [t,r,th,ph,T,U,W,F,s,c,ta,pa]=y;
    R aa=a*a;
    V rr=r*r,S=s*s, H=rr+aa, D=H-2*r, B=rr+aa*(c*c);
    V A=2*r/B, Br=2*r, St=2*(s*c), Bt=(-aa)*St;
    V Ar=(Br/r-A*Br)/B, At=(-1)*(A*Bt)/B;
    V Dr=Br+R(-2), dS=St*W, dB=Br*U+Bt*W, dA=Ar*U+At*W;
    V gtt=A+R(-1), gtp=(-a)*(S*A), gpp=S*(H+aa*(S*A));
    V gr=B/D, grr=(Br-gr*Dr)/D, grt=Bt/D;
    V dgtp=(-a)*(dS*A+S*dA);
    V dgpp=dS*(H+aa*(S*A))+S*(Br*U+(-a)*dgtp);
    // F_mu = 1/2 partial_mu(g_ab) v^a v^b - (d g_mu,b/dlambda) v^b
    V Z=T-a*(S*F), Z2=Z*Z, U2=U*U, W2=W*W, F2=F*F;
    V ft=(-1)*(dA*T+dgtp*F), fp=(-1)*(dgtp*T+dgpp*F);
    V fr=R(.5)*(Ar*Z2+Br*S*F2+grr*U2+Br*W2)-(grr*U+grt*W)*U;
    V fw=R(.5)*(At*Z2+(-2*a)*St*A*Z*F+St*H*F2+grt*U2+Bt*W2)-dB*W;
    V rate=dB/B, det=(-1)*(D*S);
    V accT=(gpp*ft-gtp*fp)/det+rate*T;
    V accF=(gtt*fp-gtp*ft)/det+rate*F;
    // Auxiliary polar contributions, used only in the averaging of t and phi.
    V one=tmp();one[k]=(k==0);
    Vec f={T,U,W,F,accT,fr/gr+rate*U,fw/B+rate*W,accF,c*W,(-1)*(s*W),
           (-aa*E)*S+a*L,L*(one/S)+(-a*E)};
    for(int i=0;i<n;++i)y[i][k+1]=f[i][k]/(k+1);
}
State at(const Vec &y,const R &h){
    State v;
    for(int i=0;i<n;++i)v[i]=y[i].p->at(h);
    return v;
}
R zero(V v,R h){
    R l=0;
    for(int j=0;j<225;++j){
        R m=(l+h)/2;
        if(sgn(v.p->at(m))==sgn(v[0]))l=m;else h=m;
    }
    return (l+h)/2;
}
int main(){
    mpf_set_default_prec(300);
    pool=new Polynomial[260];
    Vec y;for(int i=0;i<n;++i)y[i]={pool+i};
    R a,E,L,Q,r,h;
    std::string sa,se,sl,sq,sr,sh; while(std::cin>>sa>>se>>sl>>sq>>sr>>sh){ a=sa;E=se;L=sl;Q=sq;r=sr;h=sh;
        assert(h>0 && r>1 && Q>0);
        R b=r*r,D=b-2*r+a*a,A=2/r;
        R gtt=A-1,gtp=-a*A,gpp=b+a*a*(1+A);
        State v={0,r,0,0,(gpp*E+gtp*L)*b/D,0,sqrt(Q),(-gtp*E-gtt*L)*b/D,1,0,0,0};
        R time=0,polar=0,pt=0,pp=0,err=0;
        for(int step=0;;++step){
            assert(step<20000);
            for(int i=0;i<n;++i)y[i][0]=v[i];
            for(k=0;k<N;++k)rhs(y,a,E,L);
            State w=at(y,h);
            if(!sgn(polar) && v[9]>0 && w[9]<=0){
                R z=zero(y[9],h);
                State q=at(y,z);
                polar=time+z;pt=q[10]/polar;pp=q[11]/polar;
            }
            bool done=v[5]>0 && w[5]<=0;
            R z=done?zero(y[5],h):h;
            if(done)w=at(y,z);
            time+=z;
            auto [t,u,th,ph,T,U,W,F,s,c,ta,pa]=w;
            R S=s*s,H=u*u+a*a,B=u*u+a*a*c*c,d=H-2*u,m=2*u/B;
            R en=(T-m*(T-a*S*F))/B, ll=S*(H*F-a*m*(T-a*S*F))/B;
            R norm=(-en*T+ll*F)/B+(U*U/d+W*W)/B;
            R carter=W*W+c*c*(a*a*(1-en*en)+ll*ll/S);
            for(const R &q:std::array<R,5>{en-E,ll-L,norm+1,carter-Q,S+c*c-1})
                if(abs(q)>err)err=abs(q);
            if(done){
                assert(polar>0);
                std::cout<<std::setprecision(65)<<time<<" "<<polar<<" "<<(t-ta)/time+pt<<" "<<(ph-pa)/time+pp<<" "<<u<<" "<<err<<std::endl;
                break;
            }
            v=w;
        }
    }
    delete[] pool;
}
