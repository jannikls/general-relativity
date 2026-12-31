// Independently implemented interval proof. All proof decisions via Arb.
// c++ -std=c++17 -O3 -pthread cover.cpp -lflint -lmpfr -lgmp -o cover
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
using namespace std;
static slong prec;
struct Reject {};
struct B {
    arb_t t;
    B(long a=0){arb_init(t);arb_set_si(t,a);}
    B(const B& a){arb_init(t);arb_set(t,a.t);}
    B(B&& a) noexcept {arb_init(t);arb_swap(t,a.t);}
    ~B(){arb_clear(t);}
    B& operator=(B a){arb_swap(t,a.t);return *this;}
    friend B operator+(const B&a,const B&b){B z;arb_add(z.t,a.t,b.t,prec);return z;}
    friend B operator-(const B&a,const B&b){B z;arb_sub(z.t,a.t,b.t,prec);return z;}
    friend B operator-(const B&a){B z;arb_neg(z.t,a.t);return z;}
    friend B operator*(const B&a,const B&b){B z;arb_mul(z.t,a.t,b.t,prec);return z;}
    friend B operator/(const B&a,const B&b){B z;if(arb_contains_zero(b.t))throw Reject{};arb_div(z.t,a.t,b.t,prec);return z;}
    B ab()const{B z;arb_get_abs_ubound_arf(arb_midref(z.t),t,prec);return z;}
    B low()const{B z;arb_get_lbound_arf(arb_midref(z.t),t,prec);return z;}
    B mid()const{B z;arb_get_mid_arb(z.t,t);return z;}
    B root()const{if(!arb_is_nonnegative(t))throw Reject{};B z;arb_sqrt(z.t,t,prec);return z;}
    bool pos()const{return arb_is_finite(t)&&arb_is_positive(t);}
    bool nn()const{return arb_is_finite(t)&&arb_is_nonnegative(t);}
    double down()const{return arf_get_d(arb_midref(low().t),ARF_RND_FLOOR);}
};
B rat(long n,long d){return B(n)/B(d);}
B sym(const B &a){B r;arb_add_error(r.t,a.t);return r;}
B hull(const B &a,const B &b){B r;arb_union(r.t,a.t,b.t,prec);return r;}
template<class T> T sq(const T& a){return a*a;}
// Affine part on [-1,1]^3, interval remainder (not required symmetric).
struct T {
    B c,g[3],r;
    T(long a=0):c(a){}
    T(const B& a):c(a){}
    T(B a,B b,B d,B e,B f):c(std::move(a)),g{std::move(b),std::move(d),std::move(e)},r(std::move(f)){}
    B dev()const{return sym(g[0].ab()+g[1].ab()+g[2].ab())+r;}
    B range()const{return c+dev();}
    B lo()const{return (c-g[0].ab()-g[1].ab()-g[2].ab()-r.ab()).low();}
    B hi()const{return -(-*this).lo();}
    bool pos()const{return lo().pos();}
    friend T operator+(const T&a,const T&b){return {a.c+b.c,a.g[0]+b.g[0],a.g[1]+b.g[1],a.g[2]+b.g[2],a.r+b.r};}
    friend T operator-(const T&a){return {-a.c,-a.g[0],-a.g[1],-a.g[2],-a.r};}
    friend T operator-(const T&a,const T&b){return {a.c-b.c,a.g[0]-b.g[0],a.g[1]-b.g[1],a.g[2]-b.g[2],a.r-b.r};}
    friend T operator*(const T&a,const B&b){return {a.c*b,a.g[0]*b,a.g[1]*b,a.g[2]*b,a.r*b};}
    friend T operator*(const B&b,const T&a){return a*b;}
    friend T operator*(long b,const T&a){return a*B(b);}
    friend T operator*(const T&a,long b){return a*B(b);}
    friend T operator*(const T&a,const T&b){
        return {a.c*b.c,a.g[0]*b.c+a.c*b.g[0],a.g[1]*b.c+a.c*b.g[1],a.g[2]*b.c+a.c*b.g[2],
                a.c*b.r+a.r*b.c+a.dev()*b.dev()};
    }
    T linear(const B&v,const B&d,const B&e)const{return {v,g[0]*d,g[1]*d,g[2]*d,r*d+e};}
    T inv()const{
        B i=1/c,d=dev();
        return linear(i,-sq(i),sq(d)*sq(i)/(c+d));
    }
    T root()const{
        B v=c.root(), i=1/(2*v),d=dev();
        return linear(v,i,-i*sq(d)/sq(v+(c+d).root()));
    }
};
T absMajor(const T&a){
    if(a.lo().nn())return a;
    if((-a.hi()).nn())return -a;
    return T(a.range().ab());
}
T zeroTo(const B&u){T v(u/2);v.r=sym(v.c);return v;}
T radical(const T&a){return (a.lo()-rat(1,200)).pos()?a.root():zeroTo(a.hi().ab().root());}
T positivePart(const T&a){
    if(a.lo().nn())return a;
    if((-a.hi()).nn())return T();
    return zeroTo(a.hi().ab());
}
// Derivatives with respect to log x, ordinary, not factorial-scaled.
struct J{
    T v,d,dd;
    explicit J(T a,T b=T(),T c=T()):v(std::move(a)),d(std::move(b)),dd(std::move(c)){}
    friend J operator+(const J&a,const J&b){return J(a.v+b.v,a.d+b.d,a.dd+b.dd);}
    friend J operator-(const J&a,const J&b){return J(a.v-b.v,a.d-b.d,a.dd-b.dd);}
    friend J operator+(const J&a,const T&b){return J(a.v+b,a.d,a.dd);}
    friend J operator+(const T&b,const J&a){return a+b;}
    friend J operator-(const T&b,const J&a){return J(b-a.v,-a.d,-a.dd);}
    friend J operator-(const J&a,const T&b){return J(a.v-b,a.d,a.dd);}
    friend J operator*(const J&a,const J&b){return J(a.v*b.v,a.d*b.v+a.v*b.d,a.dd*b.v+2*a.d*b.d+a.v*b.dd);}
    friend J operator*(const J&a,const T&b){return J(a.v*b,a.d*b,a.dd*b);}
    friend J operator*(const T&b,const J&a){return a*b;}
    J inv()const{T i=v.inv(),h=d*i;return J(i,-i*h,i*(2*sq(h)-dd*i));}
    J diff()const{return J(d,dd);}
};
J mono(const T&v,int sign=1){return J(v,v*sign,v);}
T center(const T&D,const T&k){
    B X=rat(3,2),A=D.c*k.c;
    for(int i=0;i<10;i++){
        B h=sq(X)*(A*(X+1)+1+D.c)-4;
        X=(X-h/(X*(A*(3*X+2)+2*(1+D.c)))).mid();
    }
    B c=-X/(A*(3*X+2)+2*(1+D.c));
    T t=T(X)+(D-T(D.c))*(c*(k.c*(X+1)+1))+(k-T(k.c))*(c*D.c*(X+1));
    T kap=D*k;
    B res=(sq(t)*(kap*(t+1)+1+D)-4).range();
    B s=hull(hull(1,2),t.range());
    // Entire segment between the predictor and the root is included.
    B den=s*(kap.range()*(3*s+2)+2*(1+D.range()));
    if(!den.pos())throw Reject{};
    t.r=t.r-res/den;
    return t;
}
B half,quarter,sixteenth;
// Chart 0 = finite x, 1 = eta,X,k, 2 = zeta,D,Y, 3 = v,D,k.
// Near chart removes one x from the whole bulk before any test.
struct Cert {
    T D,k,q,a2,a,Q,kap,nh,rho,dr,F,f,Z,U,g0,gz,ma,mg,fac,b,
      g,dg,gl,gb,V,P,lagP,Px,rx,Rx,posK,hx,x,K2,ri;
    bool near;
    int chart;
    double best=1e50;
    explicit Cert(int reg,const array<T,3>& z):near(!reg),chart(reg){
        J X(0),Y(0),eta(0),ze(0),v(0),xx(0),u(0),r(0),p(0),ti(0),t2(0),W(0),Z0(0),Z1(0),G(0),Gb(0),r3(0),Pj(0);
        if(near){D=z[1];k=z[2];xx=mono(z[0]);X=xx*D;fac=D;}
        if(reg==1){eta=mono(z[0],-1);X=mono(z[1]);D=z[0]*z[1];k=z[2];Y=X*k;fac=z[1];}
        if(reg==2){ze=mono(z[0],-1);D=z[1];Y=mono(z[2]);k=z[0]*z[2];eta=ze*D;fac=1;}
        if(reg==3){v=mono(z[0],-1);D=z[1];k=z[2];ze=v*k;eta=ze*D;fac=1;}
        q=1-D;Q=radical(q);a2=D*(1-k);a=radical(a2);kap=D*k;
        T h=center(D,k),A=q*(1-k)*half,o=2*(1+D);
        x=near?z[0]:T(1);
        if(near){
            u=(xx+2).inv();
            J ris=(sq(xx)*kap+xx*o+4).inv(),i=(xx+h).inv();
            r=(xx*(2*kap)+o)*ris;ri=ris.v;K2=kap*sq(x);
            Z0=(xx-h)*i;Z1=sq(i)*(2*h);r3=(xx+3*h)*i;
            W=((xx-h)*Z0*D+2).inv();G=W*A;Gb=r3*sq(W)*(-A*D);
            mg=(K2+o*x+4)*r3.v*sq(W.v);
            Pj=(xx+2*h).inv()*(xx+8*h).inv()*(12*h);
        }else{
            u=(1+eta*2).inv();
            if(reg==3){
                J inv=(v*o+eta*v*4+1).inv();posK=inv.v;rx=v.v*posK;
                r=(v*o+2)*inv;
            }else{
                J R=Y+o+eta*4;Rx=R.v;rx=Rx.inv();posK=Y.v*rx;r=(Y*2+o)*R.inv();
            }
            J e=eta*h,i=(1+e).inv();
            Z0=(1-e)*i;Z1=e*sq(i)*2;r3=(1+e*3)*i;
            if(reg==1){
                W=(X*(1-e)*Z0+2).inv();G=W*A;Gb=X*r3*sq(W)*(-A);
                mg=Rx*r3.v*sq(W.v);hx=X.v*r3.v*sq(W.v)*(1-k)*half;
            }else{
                W=(ze*2+(1-e)*Z0).inv();G=ze*W*A;Gb=ze*r3*sq(W)*(-A);
                mg=(o+(reg==2?Y.v:T(4)))*r3.v*sq(W.v);
                // hx = |H0| X/(q Z^2 fac F) here. X*zeta=1.
                hx=r3.v*sq(W.v)*(1-k)*half;
            }
            J pj=(1+e*2).inv()*(1+e*8).inv()*(12*h);Px=pj.v;Pj=eta*pj;
        }
        T e=8*(3+(9+16*q).root()).inv(),ee=2*sq(e)*(4+e).inv();nh=T(rat(3,2))+q*e*half;
        J b0(0);
        if(reg<2){
            ti=(X+2).inv();
            if(near){
                p=(xx*(sq(X)*2+X*7+sq(3-D))-4*D)*u*sq(ti);
                b0=u*(xx*e+ee)*ti;
            }else{
                p=(sq(X)*2+X*7+sq(3-D)-eta*(4*D))*u*sq(ti);
                b0=u*(eta*ee+e)*ti;
            }
        }else{
            t2=(1+ze*2).inv();ti=ze*t2;
            p=(2+ze*7+sq(ze)*(sq(3-D)-eta*(4*D)))*u*sq(t2);
            b0=u*(ze*(D*ee)+e)*t2;
        }
        auto dot=[&](const J&j){return near?j.diff()+j:j.diff();};
        auto scale=[&](const J&j){return near?xx*j:j;};
        auto lag=[&](const J&j){J w=dot(j)-scale(r*j)*T(half);return (x*r.v*w.v-dot(w).v)*half;};
        J n=u*T(half)+r*T(quarter);
        J V0=dot(n)+scale(sq(n)-r*n*T(half))+u*(2-ti*(q*e)+p);
        J Gl=Z0*Gb,B1=1+A*half-G,ph=1+Z0*T(rat(1,5)),fh=ph*B1;
        J gg=Z1*(1+Z0*T(rat(2,5)))*B1+Z0*ph*Gl*(B1-1);
        g=gg.v;dg=dot(gg).v;rho=r.v;dr=dot(r).v;gl=Gl.v;gb=Gb.v;F=fh.v;Z=Z0.v;f=Z*F;
        V=V0.v;P=Pj.v;lagP=lag(Pj);U=u.v;b=b0.v;
        g0=f*((rho+gl)*x*V-dot(V0).v)+lag(gg);
        gz=F*((rho+gl)*x*b-b0.d-(reg<2?b:T(0)));
        if(near){
            T num=(x+h)*(2*K2*sq(h)+8*(x+h))*sq(h).inv()*U*ri;
            ma=F*U*(num+x*gb);
        }else{
            ma=F*U*((rho-2*eta.v*U)*Z.inv()+gb);
            B hi=eta.v.hi().ab();
            B low=(hi*32-1).pos()?1/hi:B(32);
            posK=posK*low;
        }
        mg=mg*F*rat(1,8);hx=hx*F;
        if(!ma.pos()||!mg.pos())throw Reject{};
    }
    bool ends(T A,const T&L,const T&C=T(0)){
        A=A-positivePart(C)*rat(1,64);
        B l=A.lo(),r=(A+L*quarter+C*sixteenth).lo();
        if(!(l-rat(1,1000000)).pos()||!(r-rat(1,1000000)).pos())return false;
        best=min({best,l.down(),r.down()});return true;
    }
    T baseline(int j)const{return j<3?nh:(sq(nh)+q*(j*j-4)).root();}
    bool freeS(const T&H,const T&N,const T&mu)const{
        return mu.pos() && (2*N.lo()*mu.lo()-H.range().ab()*q.range().ab()).nn();
    }
    bool co(){
        T c=rat(3,5),H=c*a2*P,Ht=H*x,base=g0+Ht*V+c*a2*lagP;
        T mu=sq(Z)*ma+Ht*U,z=absMajor(Z),bG=absMajor(gz),loss=fac*(z*bG+Ht*b);
        T cost=q*sq(fac)*quarter*(sq(gz)*ma.inv()+Ht*sq(b)*U.inv());
        T sigma,C,Hb,hh;
        if(near){
            sigma=f*(K2-4)*ri+(f*gl+H)*x;C=-H*ri.inv();Hb=absMajor(F*gb);
        }else{
            if(chart==3){
                T pk; // recover Y x/R from v, independently of lower bound on 1/eta
                // x/R = v / (1 + o v + 4 eta v). Y x/R = rho - o x/R, divided by 2.
                pk=(rho-2*(1+D)*rx)*half;
                if(!(rat(7,4)*f*pk-c*a*quarter*Px*kap*pk.inv()).pos())return false;
                posK=posK*rat(1,8);
            }
            sigma=f*(posK-4*rx)+c*a2*Px;C=-c*a2*Px*Rx;hh=Q*z*absMajor(hx);
        }
        for(int j=1;j<=6;j++){
            bool tail=j==6; T N=baseline(j),s=j==1?T(rat(7,2)):T(j==2?7:2*j+4);
            bool ok=false,cheap=!tail&&freeS(loss,N,mu);
            for(B l:{quarter,half,rat(7,10)}){
                B share=near?l:rat(9,16);
                T A=base+mu*max(j*j-4,0)-loss*N;
                if(!cheap)A=A-cost*(tail?1/(1-share-rat(1,24)):B(1));
                if(tail){
                    A=A-mu*(36*share);
                    if(near){
                        T M=F*positivePart((4-K2)*ri)+z*Hb*x;
                        A=A-a2*sixteenth*sq(M)*(ma*l).inv();
                    }else{
                        A=A-a2*sixteenth*sq(positivePart(-sigma))*(mu*sixteenth).inv();
                        if(!(mu*half-sq(hh)*rat(1,3)*mg.inv()).pos())return false;
                    }
                }
                T L=a*((tail?T():2*j*sigma)-s*mu);
                T Cfull=near?C+4*q*sq(Z)*mg*a2:C;
                T hf=(!near&&!tail)?sq(j*hh)*quarter*mg.inv():T();
                if((j*D-a*quarter).lo().nn()){
                    ok=ends(A-hf,L,Cfull);
                }else if((D.lo()-rat(1,500)).pos()){
                    T t=a*quarter*D.inv();
                    ok=ends(A-hf-loss*2*sq(q)*t*positivePart(t-j)*N.inv(),L,Cfull);
                }
                if(!ok&&near)ok=ends(A,L-(z*bG+Ht*b)*2*q*a,Cfull);
                if(!ok){
                    T L1=L-2*q*a*b*(near?Ht:c*(1-k)*P*fac);
                    if(near)ok=ends(A-sq(bG)*q*quarter*mg.inv(),L1,C);
                    else if(tail)ok=ends(A-sq(bG*Q)*mg.inv(),L1,C);
                    else ok=ends(A-hf,L1,C)&&ends(A-sq(j*hh+bG*Q)*quarter*mg.inv()+2*j*bG*z*fac*q,L1,C);
                }
                if(ok||!near||!tail)break;
            }
            if(!ok)return false;
        }
        return true;
    }
    // Axisymmetric extension, no Lagrangian bump and no Coulomb factor.
    bool axial(){
        T z=absMajor(Z),bG=absMajor(gz),loss=fac*z*bG,mu=sq(Z)*ma;
        T A=g0-loss*nh;
        if(!freeS(loss,nh,mu))A=A-q*sq(fac*gz)*quarter*ma.inv();
        T L=-a*mu;
        if(near&&ends(A,L-2*q*a*z*bG,4*q*sq(Z)*mg*a2))return true;
        return ends(A-q*sq(bG)*quarter*mg.inv(),L);
    }
    bool counter(){
        T s=near?K2-4:rho-1, d=near?s*ri:s;
        for(int p=-1;p<=1;p++){
            if(p<0?s.lo().pos():(-s.hi()).pos())continue;
            T A=g0,E=gz,M=ma;
            if(p==1){
                A=A-f*d*V-half*(d*(2*dg-rat(3,2)*rho*x*g)+dr*x*g+sq(d)*(2*positivePart(g)-g));
                E=E-F*d*b;M=M-F*d*U*Z.inv();
            }
            if(!M.pos())return false;
            T mu=sq(Z)*M,z=absMajor(Z),bG=absMajor(E),loss=z*fac*bG;
            T cost=q*sq(fac*E)*quarter*M.inv(),sig;
            if(near&&p<0)sig=f*(d+gl*x);
            for(int j=1;j<=6;j++){
                T slope=j==1?T(rat(11,4)):j==2?T(rat(31,5)):T(2*j-4);
                T ex=j<3?slope*quarter:T(1),N=baseline(j);
                bool ok=false,tail=j==6,cheap=!tail&&freeS(loss,N,mu);
                for(B l:{quarter,half,rat(7,10)}){
                    T base=A+mu*max(j*j-4,0)-loss*N;
                    if(!cheap)base=base-cost*(tail?1/(1-l):B(1));
                    if(tail){
                        base=base-36*mu*l;
                        if(near&&p<0&&!Z.lo().nn())
                            base=base-a2*sixteenth*sq(F*positivePart(-d))*(ma*l).inv();
                    }
                    T L=a*(slope*mu-(tail?T():2*j*sig)-loss*Q*ex);
                    ok=(near&&ends(base,L-2*z*bG*q*a))||ends(base-sq(bG)*q*quarter*mg.inv(),L);
                    if(ok||!tail)break;
                }
                if(!ok)return false;
            }
        }
        return true;
    }
};

// Spin harmonics, level-major ordering, Schur reduction of ell >= 8.
B cosine(int i,int j,int s,int m){
    int l=min(i,j);
    if(l<max(s,abs(m))||abs(i-j)>1)return B();
    if(i==j)return rat(-s*m,l*(l+1));
    int n=l+1;
    return rat((n*n-s*s)*(n*n-m*m),n*n*(4*n*n-1)).root();
}
B ladder(int l){return B((l-1)*(l+2)).root();}
bool angular(int m,B d,B offset,double &floor){
    B m1=(7*sq(d)-16)/(16-sq(d)),m2=-d*(8+sq(d))/(16-sq(d));
    vector<pair<int,int>> idx;
    for(int l=7;l>=abs(m);--l)for(int s=1;s<=min(l,2);s++)idx.push_back({l,s});
    int n=idx.size();B a[13][13];
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        auto [l,s]=idx[i];auto [k,t]=idx[j];B w;
        if(s==t){
            w=(3+(s==1?m1:-m1))*cosine(l,k,s,m)*quarter;
            if(l==k)w=w+B((l-1)*(l+2))+(s==2?sq(d)-4:B(0))+offset*quarter;
        }else{
            int h=s==2?l:k,b=s==1?l:k;
            B mix=cosine(h,b,2,m)*ladder(b)-ladder(h)*cosine(h,b,1,m);
            w=-m2*mix*quarter;
            if(l==k)w=w-d*ladder(l);
        }
        if(l==7&&i==j)w=w-rat(1,58);
        a[i][j]=w;
    }
    double v=1e20;
    for(int j=0;j<n;j++){
        if(!a[j][j].pos())return false;
        v=min(v,a[j][j].down());
        for(int i=j+1;i<n;i++)for(int k=j+1;k<=i;k++)
            a[i][k]=a[i][k]-a[i][j]*a[k][j]/a[j][j];
    }
    floor=min(floor,v);return true;
}
bool angles(){
    for(int m:{1,2,-1,-2,0}){
        B off=m==0?B(1):m==1?rat(3,2):m==2?B(3):m==-1?rat(-3,4):rat(-11,5);
        int failed=0;double y=1e9;
        for(int i=0;i<256;i++)if(!angular(m,hull(rat(i,256),rat(i+1,256)),off,y))failed++;
        printf("angular m=%d leaves=256 failed=%d min_pivot_down=%a\n",m,failed,y);
        if(failed)return false;
    }
    return true;
}
// Integer dyadic coordinates in units of 2^-36. Each initial cube has
// 4^3 seeds. N is preorder split, A accepted, X excluded, F unresolved.
using L=long long;
constexpr L unit=1LL<<36;
struct Cube{L a[3],w[3];};
struct Row{
    long tested=0,passed=0,out=0,fail=0;int depth=0;
    double floor=1e9;string tree;
    void walk(Cube c,int slab,int sign,int dep){
        int reg=max(0,slab-2);
        if(reg==3&&(__int128)c.a[0]*c.a[2]>(__int128)unit*unit/8){
            ++out;tree+='X';return;
        }
        ++tested;depth=max(dep,depth);
        array<T,3> z;
        for(int i=0;i<3;i++){z[i].c=rat(2*c.a[i]+c.w[i],2*unit);z[i].g[i]=rat(c.w[i],2*unit);}
        try{
            Cert check(reg,z);
            bool pass=sign>0?check.co():sign<0?check.counter():check.axial();
            if(pass&&(reg!=0||dep>=(slab==0?7:6))){
                ++passed;floor=min(floor,check.best);tree+='A';return;
            }
        }catch(Reject&){}
        if(dep>=26||fail>=5){
            ++fail;tree+='F';
            if(fail<=5)fprintf(stderr,"unresolved slab=%d sign=%d depth=%d starts=%lld,%lld,%lld\n",slab,sign,dep,c.a[0],c.a[1],c.a[2]);
            return;
        }
        L sizes[4][3]={{3,8,8},{64,1,8},{64,8,2},{32,8,8}};
        int j=0;for(int i=1;i<3;i++)if(c.w[i]*sizes[reg][i]>c.w[j]*sizes[reg][j])j=i;
        tree+='N';c.w[j]/=2;walk(c,slab,sign,dep+1);c.a[j]+=c.w[j];walk(c,slab,sign,dep+1);
    }
};
int main(int argc,char**argv){
    if(argc!=4)return 2;
    const string bits(argv[1]), threads(argv[2]);
    if((bits!="256" && bits!="512") || threads.size()!=1 ||
       threads[0]<'1' || threads[0]>'8')return 2;
    prec=bits=="256"?256:512;
    int nt=threads[0]-'0';
    half=rat(1,2);quarter=rat(1,4);sixteenth=rat(1,16);
    cout<<"FLINT="<<FLINT_VERSION<<" bits="<<prec<<" threads="<<nt<<" target=1/1000000"<<endl;
    if(!angles())return 3;
    ofstream out(argv[3]);if(!out)return 4;
    long tested=0,passed=0,outs=0,fail=0;
    for(int sign:{1,-1,0})for(int slab=0;slab<6;slab++){
        L ranges[6][4]={{0,2*unit,unit,unit},{2*unit,2*unit,unit,unit},{4*unit,4*unit,unit,unit},
            {0,unit/8,8*unit,unit},{0,unit/8,unit,4*unit},{0,unit/4,unit,unit}};
        Row data[64];atomic<int> next{0};
        auto work=[&](){
            for(int i;(i=next++)<64;){
                Cube c{};
                for(int j=0;j<3;j++){c.w[j]=ranges[slab][j+1]/4;c.a[j]=((i>>(4-2*j))&3)*c.w[j]+(j?0:ranges[slab][0]);}
                data[i].walk(c,slab,sign,0);
            }
            flint_cleanup();
        };
        vector<thread> pool;for(int t=1;t<nt;t++)pool.emplace_back(work);work();for(auto&t:pool)t.join();
        Row s;
        for(int i=0;i<64;i++){
            Row&r=data[i];s.tested+=r.tested;s.passed+=r.passed;s.out+=r.out;s.fail+=r.fail;
            s.floor=min(s.floor,r.floor);s.depth=max(s.depth,r.depth);
            out<<sign<<" "<<slab<<" "<<i<<" "<<r.tree<<"\n";
        }
        cout<<"sign="<<sign<<" slab="<<slab<<" tested="<<s.tested<<" accepted="<<s.passed<<" outside="<<s.out<<" failed="<<s.fail<<" depth="<<s.depth;
        printf(" lower_down=%a\n",s.floor);fflush(stdout);
        if(s.tested+s.out!=2*(s.passed+s.out+s.fail)-64)return 5;
        tested+=s.tested;passed+=s.passed;outs+=s.out;fail+=s.fail;
    }
    out.close();
    cout<<"TOTAL tested="<<tested<<" accepted="<<passed<<" outside="<<outs<<" failed="<<fail<<endl;
    return (out.fail()||fail||tested!=142693||passed!=71889||outs!=67)?6:0;
}
