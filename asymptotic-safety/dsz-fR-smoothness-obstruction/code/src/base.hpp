// Real and complex ball primitives and local derivatives adapted from an earlier matching implementation.
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/fmpz.h>
#include <flint/arb_mat.h>
#include <flint/acb_mat.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
// Real-ball primitives adapted from the earlier implementation.
using namespace std;
slong bits;
void require(bool ok,const std::string& msg) { if(!ok) throw std::runtime_error(msg); }
struct B {
    arb_t v;
    B(slong a=0) {arb_init(v); arb_set_si(v,a);}
    B(const B& b) {arb_init(v);arb_set(v,b.v);}
    B& operator=(const B& b) {arb_set(v,b.v);return *this;}
    ~B(){arb_clear(v);}
    bool pos()const{return arb_is_finite(v)&&arb_is_positive(v);}
    bool nz()const{return arb_is_finite(v)&&!arb_contains_zero(v);}
};
B ball(arb_srcptr x){B y;arb_set(y.v,x);return y;}
B mid(B x){arb_get_mid_arb(x.v,x.v);return x;}
B sqrt(B x){require(x.pos(),"sqrt");arb_sqrt(x.v,x.v,bits);return x;}
B pi(){B x;arb_const_pi(x.v,bits);return x;}
B two(int n){B x(1);arb_mul_2exp_si(x.v,x.v,n);return x;}
B err(B x,const B& r){arb_add_error(x.v,r.v);return x;}
B absval(B x){arb_abs(x.v,x.v);return x;}
B operator+(B x,const B& y){arb_add(x.v,x.v,y.v,bits);return x;}
B operator-(B x,const B& y){arb_sub(x.v,x.v,y.v,bits);return x;}
B operator*(B x,const B& y){arb_mul(x.v,x.v,y.v,bits);return x;}
B operator/(B x,const B& y){require(y.nz(),"division");arb_div(x.v,x.v,y.v,bits);return x;}
B operator-(B x){arb_neg(x.v,x.v);return x;}
B sqr(const B& x){return x*x;}
std::string decimal(const B& x,int digits=40){
    B scale;arb_ui_pow_ui(scale.v,10,digits,bits);
    B y=x*scale, n;
    require(arb_is_finite(y.v),"nonfinite");
    fmpz_t z; fmpz_init(z);
    arf_get_fmpz(z,arb_midref(y.v),ARF_RND_NEAR);
    arb_set_fmpz(n.v,z);
    bool negative=fmpz_sgn(z)<0;
    fmpz_abs(z,z);
    char *buf=fmpz_get_str(nullptr,10,z);
    std::string s(buf);flint_free(buf);fmpz_clear(z);
    if(!(1-2*absval(y-n)).pos()){arb_fprintn(stderr,x.v,45,0); throw std::runtime_error(" decimal enclosure too wide");}
    if(s.size()<=size_t(digits)) s.insert(0,digits+1-s.size(),'0');
    s.insert(s.size()-digits,".");
    return (negative?"-":"")+s;
}
// Complex discs are over-enclosed by rectangles. Norms below are uniform
// bounds in the disk algebra, not just estimates on the real axis.
struct Z {
    acb_t v;
    Z(slong x=0){acb_init(v);acb_set_si(v,x);}
    explicit Z(const B& x){acb_init(v);acb_set_arb(v,x.v);}
    Z(const Z& x){acb_init(v);acb_set(v,x.v);}
    Z& operator=(const Z& x){acb_set(v,x.v);return *this;}
    ~Z(){acb_clear(v);}
    B norm()const{B x;acb_abs(x.v,v,bits);return x;}
    bool nz()const{return acb_is_finite(v)&&!acb_contains_zero(v);}
};
Z operator+(Z x,const Z& y){acb_add(x.v,x.v,y.v,bits);return x;}
Z operator-(Z x,const Z& y){acb_sub(x.v,x.v,y.v,bits);return x;}
Z operator*(Z x,const Z& y){acb_mul(x.v,x.v,y.v,bits);return x;}
Z operator/(Z x,const Z& y){require(y.nz(),"acb denominator");acb_div(x.v,x.v,y.v,bits);return x;}
Z disk(B rad){Z x;acb_add_error_arb(x.v,rad.v);return x;}
struct Local {Z G,Gh,Gp,Gq;};
Local local(Z r,Z f,Z p,Z q,bool second=false){
    Z T=3*f+(3+r/2)*p,S=2*f+(3-5*r/2)*p+(3*r/2-3)*(3*r/2-3)*q;
    Z t1=5*(2*r+6)*(126+54*r-2*r*r)/6912;
    Z t2=5*(2*r+6)*(r/2-3)*(0-4*r-6)/6912;
    Z c1=(42+2*r)/384,c2=(378-156*r-41*r*r/2)/768;
    Z K=second?r*(r/6-1)*13/128:(r/6-1)*(13*r/2-9)/64;
    Z U=t1*p-2*t2*r*q,A=4*f-2*r*p-U/T;
    require(S.nz(),"scalar division");
    Z Ah=4+3*U/(T*T),Ap=0-2*r-t1/T+(3+r/2)*U/(T*T),Aq=2*t2*r/T;
    return {(c1*p+c2*q-A*S)/K,(0-Ah*S-2*A)/K,
            (c1-Ap*S-A*(3-5*r/2))/K,(c2-Aq*S-A*(3*r/2-3)*(3*r/2-3))/K};
}
B upper(const B& v){
    B x;arb_get_ubound_arf(arb_midref(x.v),v.v,bits);
    require(arb_is_finite(x.v),"upper");return x;
}
B maxb(B x,B y){
    x=upper(x);y=upper(y);
    return arf_cmp(arb_midref(x.v),arb_midref(y.v))>0?x:y;
}
B expb(B x){arb_exp(x.v,x.v,bits);return x;}
B num(const char *s){B v; require(!arb_set_str(v.v,s,bits),"decimal string");return v;}
B logb(B x){require(x.pos(),"log");arb_log(x.v,x.v,bits);return x;}
B rad(B x){return upper(absval(x-mid(x)));}
B mag(B x){return upper(absval(x));}
B a(){return B(18)/13;}
void see(std::string msg,std::initializer_list<B> vv,int digits=12){
    std::cerr<<msg<<" ";
    for(auto& x:vv){arb_fprintn(stderr,x.v,digits,0);std::cerr<<" ";}
    std::cerr<<"\n";
}
string show(const B& b,int n=9){
    char *s=arb_get_str(b.v,n,0);
    string r=s;flint_free(s);return r;
}
double dbl(B b){return arf_get_d(arb_midref(b.v),ARF_RND_NEAR);}
bool lt(B x,B y){return (y-x).pos();}
B span(B x,B y){return err((x+y)/2,(y-x)/2);}
B power(B x,int k){arb_pow_ui(x.v,x.v,k,bits);return x;}
using Y=array<B,3>;
template<class X> struct Field {
    X T,S,k,N,H,P,Q;
    Field(X r,X h,X p,X q,int chart=0){
        X a=3+r/2,b=3-5*r/2,d=9*(r-2)*(r-2)/4;
        X f=5*(r+3)*(63+r*(27-r))/1728;
        X g=5*r*(r+3)*(6-r)*(2*r+3)/1728;
        X l=(21+r)/192,m=(756-r*(312+41*r))/1536;
        T=3*h+a*p;S=2*h+b*p+d*q;
        k=(r-6)*(chart==1?X(1):r)*(chart==2?X(13):13*r-18)/768;
        X ratio=(f*p-g*q)/T, A=4*h-2*r*p-ratio;
        N=l*p+m*q-S*A;
        H=-2*A-S*(4+3*ratio/T);
        P=l-b*A+S*(2*r+(f-a*ratio)/T);
        Q=m-d*A-S*g/T;
    }
};
using F=Field<B>;
F field(B r,Y y,int chart=0){return F(r,y[0],y[1],y[2],chart);}
void addmul(B& s,const B& x,const B& y){arb_addmul(s.v,x.v,y.v,bits);}
using Poly=vector<B>;
B dot(const Poly& x,const Poly& y,int j,int begin=0){
    B z;
    for(int i=max(begin,j+1-int(y.size()));i<=min(j,int(x.size())-1);i++)
        addmul(z,x[i],y[j-i]);
    return z;
}
Poly mul(const Poly& x,const Poly& y){
    Poly z(x.size()+y.size()-1);
    for(int i=0;i<int(z.size());i++)z[i]=dot(x,y,i);
    return z;
}
Poly scale(Poly x,B y){for(auto& u:x)u=u*y;return x;}
void inc(Poly& x,const Poly& y,int sign=1){
    if(x.size()<y.size())x.resize(y.size());
    for(size_t i=0;i<y.size();i++)x[i]=sign>0?x[i]+y[i]:x[i]-y[i];
}
Poly lin(B v,B d,B c,B m){return {c+m*v,m*d};}
B sumabs(const Poly& p,int start=0){
    B s;for(int i=start;i<int(p.size());i++)s=s+absval(p[i]);return upper(s);
}
B eval(const Poly& p){B s;for(auto& t:p)s=s+t;return s;}
B range(const Poly& p){return err(p[0]+p[1]/2,mag(p[1]/2)+sumabs(p,2));}
// Coefficients in tau where r = u + d tau.
struct Coeff {
    Poly r,A,b,D,f,g,l,m,k;
    Coeff(B u,B d,int chart=0):r{u,d}{
        auto L=[&](B x,B y){return lin(u,d,x,y);};
        A=L(3,B(1)/2);b=L(3,B(-5)/2);
        D=scale(mul(L(-2,1),L(-2,1)),B(9)/4);
        f=mul(r,L(27,-1));f[0]=f[0]+63;
        f=scale(mul(L(3,1),f),B(5)/1728);
        g=scale(mul(mul(r,L(3,1)),mul(L(6,-1),L(3,2))),B(5)/1728);
        l=scale(L(21,1),B(1)/192);
        m=scale(mul(r,L(312,41)),B(-1)/1536);m[0]=m[0]+B(756)/1536;
        k=scale(mul(L(-6,1),chart==2?Poly{13}:L(-18,13)),B(1)/768);
        if(chart!=1)k=mul(k,r);
    }
};
// Cleared residual. No coefficient truncation in this calculation.
struct Trace {
    Poly T,S,L,U,V;
    Trace(const Coeff& c,const Poly& h,const Poly& p,const Poly& q){
        T=scale(h,3);inc(T,mul(c.A,p));
        S=scale(h,2);inc(S,mul(c.b,p));inc(S,mul(c.D,q));
        L=scale(h,4);inc(L,scale(mul(c.r,p),-2));
        U=mul(c.f,p);inc(U,mul(c.g,q),-1);
        V=mul(c.l,p);inc(V,mul(c.m,q));
    }
};
Poly der(const Poly& p){Poly x(p.size()-1);for(size_t i=1;i<p.size();i++)x[i-1]=i*p[i];return x;}
using Triple=array<Poly,3>;
// Recurrence adapted from an earlier independent recurrence, using U/T division.
Triple predict(const Coeff& c,Y y,B step,int n,int chart=0,B lam=0){
    Triple u; for(int i=0;i<3;i++){u[i].resize(n+1);u[i][0]=chart?y[i]:mid(y[i]);}
    auto& h=u[0];auto& p=u[1];auto& q=u[2];
    Poly T(n+1),S(T),U(T),P(T),W(T);
    for(int j=0;j<=(chart?n:n-1);++j){
        auto row=[&](){
            T[j]=3*h[j]+dot(c.A,p,j);
            S[j]=2*h[j]+dot(c.b,p,j)+dot(c.D,q,j);
            U[j]=(dot(c.f,p,j)-dot(c.g,q,j)-dot(T,U,j,1))/T[0];
            P[j]=4*h[j]-2*dot(c.r,p,j)-U[j];
        };
        row();
        B v=dot(c.l,p,j)+dot(c.m,q,j)-dot(S,P,j);
        if(chart&&j){
            q[j]=(v-dot(c.k,W,j,1))/(c.k[0]*(j-lam));
            W[j]=j*q[j];row();
        }else if(!chart){
            q[j+1]=mid((step*v-dot(c.k,W,j,1))/(c.k[0]*(j+1)));
            W[j]=(j+1)*q[j+1];
        }
        if(j<n){
            h[j+1]=step*p[j]/(j+1);p[j+1]=step*q[j]/(j+1);
            if(!chart){h[j+1]=mid(h[j+1]);p[j+1]=mid(p[j+1]);}
        }
    }
    return u;
}
Y defect(const Coeff& c,const Triple& y,B d){
    Trace t(c,y[0],y[1],y[2]);
    Poly H=der(y[0]),P=der(y[1]),W=mul(c.k,der(y[2]));
    inc(H,scale(y[1],d),-1);inc(P,scale(y[2],d),-1);inc(W,scale(t.V,d),-1);
    Poly U=mul(t.L,t.T);inc(U,t.U,-1);
    Poly residual=mul(t.T,W);inc(residual,scale(mul(t.S,U),d));
    return {sumabs(H),sumabs(P),sumabs(residual)};
}
