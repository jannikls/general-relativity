#include <grproof/arb_core.hpp>
#include <flint/arb_poly.h>
#include <iostream>
#include <sstream>
#include <cmath>
#include <iomanip>
#include <array>
using namespace grproof;
using namespace std;
namespace peak {
using B=Arb;
B sym(B a){return inflate(B(),upper(abs(a)));}
string dec(B x,int n=64){return owned_string(arb_get_str(mid(x).v,n,ARB_STR_NO_RADIUS));}
double val(B x){return arf_get_d(arb_midref(x.v),ARF_RND_NEAR);}
thread_local bool debug=false;
// Chebyshev basis in 2t-1. Store the nonnegative Laurent coefficients,
// so y(t)=a[0]+2 sum_{k>0} a[k] T_k(2t-1).
struct P {
    ArbPoly p;
    P()=default;
    P(long a){arb_poly_set_si(p.v,a);}
    P(B a){arb_poly_set_arb(p.v,a.v);}
    int len()const{return int(arb_poly_length(p.v));}
    B at(int i)const{B b;arb_poly_get_coeff_arb(b.v,p.v,abs(i));return b;}
    void set(int i,B b){arb_poly_set_coeff_arb(p.v,i,b.v);}
    P clean(int n)const{
        P a;
        for(int i=0;i<min(n,len());i++)a.set(i,mid(at(i)));
        return a;
    }
    B end()const{B u;arb_poly_evaluate(u.v,p.v,B(1).v,precision);return 2*u-at(0);}
    B norm(int from=0)const{
        B u;
        for(int i=from;i<len();i++)u=u+abs(at(i))*(i?2:1);
        return upper(u);
    }
    P der()const{
        P d;
        B a[2];
        for(int i=len()-1;i>0;i--){a[i%2]=a[i%2]+at(i)*(4*i);d.set(i-1,a[i%2]);}
        return d;
    }
    friend P operator-(const P&a){P r;arb_poly_neg(r.p.v,a.p.v);return r;}
    friend P operator+(const P&a,const P&b){
        P r;arb_poly_add(r.p.v,a.p.v,b.p.v,precision);return r;
    }
    friend P operator-(const P&a,const P&b){
        P r;arb_poly_sub(r.p.v,a.p.v,b.p.v,precision);return r;
    }
    friend P operator*(const P&a,const P&b){
        if(!a.len()||!b.len())return P();
        if(b.len()>a.len())return b*a;
        P r;
        if(b.len()==1){arb_poly_scalar_mul(r.p.v,a.p.v,b.p.v->coeffs,precision);return r;}
        int n=b.len()-1;
        ArbPoly u,v,w;
        arb_poly_shift_left(u.v,a.p.v,n);
        arb_poly_shift_left(v.v,b.p.v,n);
        for(int i=1;i<=n;i++){
            arb_poly_set_coeff_arb(u.v,n-i,a.p.v->coeffs+i);
            arb_poly_set_coeff_arb(v.v,n-i,b.p.v->coeffs+i);
        }
        arb_poly_mul(w.v,u.v,v.v,precision);
        arb_poly_shift_right(r.p.v,w.v,2*n);
        return r;
    }
};
P coord(){P t(B(1)/2);t.set(1,B(1)/4);return t;}
// Jets at fixed matching endpoints, with optional parameter intervals.
constexpr int dim=4, countJ=15;
constexpr int idx(int i,int j){return i>j?idx(j,i):5+i*(9-i)/2+(j-i);}
struct J {
    array<P,countJ> c;
    J(long n=0){c[0]=P(n);}
    J(B x){c[0]=P(x);}
    J(P x){c[0]=std::move(x);}
    P& operator[](int i){return c[i];}
    const P& operator[](int i)const{return c[i];}
    B value()const{return c[0].at(0);}
    friend J operator-(J a){for(auto& x:a.c)x=-x;return a;}
    friend J operator+(J a,const J&b){for(int i=0;i<countJ;i++)a[i]=a[i]+b[i];return a;}
    friend J operator-(J a,const J&b){for(int i=0;i<countJ;i++)a[i]=a[i]-b[i];return a;}
    friend J operator*(const J&a,const J&b){
        J r;
        for(int i=0;i<countJ;i++){
            r[i]=a[0]*b[i];
            if(i)r[i]=r[i]+a[i]*b[0];
        }
        for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){
            int k=idx(i,j);r[k]=r[k]+a[i+1]*b[j+1];
        }
        return r;
    }
    friend J operator/(const J&a,const J&b){
        require(b[0].len()==1,"nonconstant denominator");
        J g=B(1)/b.value(),t=(b-b.value())*g;
        return a*(g*(1-t+t*t));
    }
};
using V=array<B,4>;
using Params=array<J,4>;
Params vars(const V& x){
    Params v;for(int i=0;i<4;i++){v[i]=x[i];v[i][i+1]=1;}return v;
}
template<class T> T U(const T&H,const T&e,const T&l,const T&s){
    T G=l/H,J2=s*H*H;
    return (G*(e+1)*(e-2)-J2*G*(e+2)-(e+1)+J2)/(2*(e+1)*e);
}
template<class T> array<T,4> equation(int i,T t,array<T,4> X,T L,T R){
    auto [H,e,l,s]=X;
    T G=l/H,j=s*H*H,u=U(H,e,l,s),lam=2+6*G-(1-3*e)*u;
    if(i==0){
        T w=1-t,z=t*(2-t),xx=-j*w*w,C=(1+xx+e)*(1+xx+e)-4*xx;
        return {z*C,(-G*G*j*z+u*j*w*w-lam)*C-4*j*z*(G*(1-xx+e)-(1+xx+e)),
            4*j*z*w*(e-1+xx)-2*w*C,-z*C};
    }
    T v=i==1?T(1):t,x=i==1?L+(R-L)*t:-R;
    if(i==2)H=-H;
    T p=v+x,q=v-x,c=q*q+e*v*v,d=p*p+e*v*v,D=x*x-2*H*x*v+j*v*v,W=G*(x*x+j*v*v);
    T Z=(2*H*(1+e)*v+G*(e*e*x+2*e*e*v-e*j*x-e*x+4*e*v-2*j*x+2*j*v-2*x+2*v)
        -(1+e)*x+j*x-2*j*v)/(1+e);
    T A=p*D*c,f=d*c,b=(D*v-2*W*p)*c+2*D*q*v*p,c2=-p*D*(u*(x-v)*c+Z*v*v);
    if(i==1)return {-A/(R-L),-f,-b,-c2};
    return {-A*v*v/R,-f,-b+A*v/R,-c2};
}
template<class T> T match(array<T,4> X,T u,T v,T R){
    auto [H,e,l,s]=X;
    T G=l/H,j=s*H*H,p=1+R,q=1-R,c=q*q+e,d=p*p+e,D=R*R-2*H*R+j,W=G*(R*R+j);
    return d*q*v+c*p*u+(2*D-2*W*p*q)*u*v;
}
// Approximate tau solve. Only the subsequent polynomial defect is trusted.
struct Solver {
    int n;
    ArbMat lu;
    vector<slong> perm;
    Solver(int size,const P&A,const P&B0):n(size),lu(n,n),perm(n){
        ArbMat m(n,n);
        for(int j=0;j<n;j++){
            P v;v.set(j,1);
            P w=A*v.der()-B0*v;
            for(int i=0;i<n;i++)m.set(i,j,mid(w.at(i)));
        }
        require(arb_mat_approx_lu(perm.data(),lu.v,m.v,precision),"tau factor");
    }
    P operator()(const P&b)const{
        ArbMat rhs(n,1),x(n,1);
        for(int i=0;i<n;i++)rhs.set(i,0,mid(b.at(i)));
        arb_mat_approx_solve_lu_precomp(x.v,perm.data(),lu.v,rhs.v,precision);
        P p;for(int i=0;i<n;i++)p.set(i,mid(x(i,0)));return p;
    }
};
J trial(const Params&E,int i,int n,P&cache){
    const auto&[A,f,b,c]=E;
    P y=cache;
    if(!y.len()){
        P t=coord();
        y=i==1?P(B("-1.6"))+P(B("1.7"))*t:(i==2?P(B("-.72")):P());
    }
    int start=min(n,42);
    for(int k=start;;k=min(n,2*k)){
        auto residual=[&](){return f[0]+(b[0]+c[0]*y)*y-A[0]*y.der();};
        int rounds=(k==start&&cache.len()==0)?7:1;
        for(int j=0;j<rounds;j++){
            auto d=Solver(k,A[0],b[0]+2*c[0]*y)(residual());
            y=(y+d).clean(k);
            if(d.norm()<B("1e-16"))break;
        }
        if(k==n)break;
    }
    Solver solve(n,A[0],b[0]+2*c[0]*y);
    for(int k=0;k<2;k++)y=(y+solve(f[0]+(b[0]+c[0]*y)*y-A[0]*y.der())).clean(n);
    cache=y;
    J z(y);
    for(int i1=1;i1<=4;i1++)
        z[i1]=solve(f[i1]+(b[i1]+c[i1]*y)*y-A[i1]*y.der());
    J dz;
    for(int k=0;k<5;k++)dz[k]=z[k].der();
    J r=f+(b+c*z)*z-A*dz;
    for(int k=5;k<countJ;k++)z[k]=solve(r[k]);
    return z;
}
struct Data {
    J ang,rad;
    array<B,3> f;
    array<array<B,4>,3> m;
    Data(J a,J r):ang(a),rad(r){
        f={a.value(),r.value(),a[1].at(0)*r[2].at(0)-a[2].at(0)*r[1].at(0)};
        for(int j=0;j<4;j++){
            auto u=[&](J&g,int k){return g[idx(k,j)].at(0)*(1+(k==j));};
            m[0][j]=a[j+1].at(0);m[1][j]=r[j+1].at(0);
            m[2][j]=u(a,0)*r[2].at(0)+a[1].at(0)*u(r,1)-u(a,1)*r[1].at(0)-a[2].at(0)*u(r,0);
        }
    }
    V step(const array<B,3>&y)const{
        ArbMat a(3,3),b(3,1),c(3,1);
        for(int i=0;i<3;i++){b.set(i,0,-y[i]);for(int j=0;j<3;j++)a.set(i,j,m[i][j]);}
        require(arb_mat_solve(c.v,a.v,b.v,precision),"Jacobian");
        return {c(0,0),c(1,0),c(2,0),0};
    }
};
// Verify sign in the angular coordinate 2t-1=cos(theta).
// Interpolate on a uniform angular grid. Bound
// variation by its absolute second derivative sum, including the unsampled tail.
B positive(const P&p){
    B slope,tail;
    int n=min(65,p.len());
    for(int k=1;k<n;k++)slope=slope+2*k*k*abs(p.at(k));
    tail=p.norm(n);
    for(int m=32;m<=8192;m*=2){
        B diff=upper(tail+slope*pi()*pi()/(8*m*m)),lo;
        for(int i=0;i<=m;i++){
            B x,theta=B(i)/m;arb_cos_pi(x.v,theta.v,precision);
            B a,b;
            for(int j=n-1;j>=1;j--){B t=2*x*a-b+p.at(j);b=a;a=t;}
            // Interval Clenshaw can widen for high orders. Tighten by exact-point trig.
            B v=lower(p.at(0)+2*(x*a-b));
            if(!(v>diff)){
                v=p.at(0);
                for(int j=1;j<n;j++){
                    B t;arb_cos_pi(t.v,(theta*j).v,precision);v=v+2*t*p.at(j);
                }
                v=lower(v);
            }
            if(i==0||v<lo)lo=v;
            if(!(lo>diff))break;
        }
        if(lo>diff && lo>diff*2)return lower(lo-diff);
    }
    throw domain_error("comparison polynomial");
}
P weight(int i){
    P t=coord(),w=t+1;
    return i==0?w:(i==1?w*w*w:P(1));
}
using Errors=array<B,countJ>;
struct Defect{
    Errors D,D1,D2;
    Defect(const J&v){
        for(int k=0;k<countJ;k++){
            D[k]=v[k].norm();D1[k]=v[k].der().norm();D2[k]=v[k].der().der().norm();
        }
    }
    void widen(const J& v,const V&width){
        Defect b(v);
        for(auto pair:{make_pair(&D,&b.D),make_pair(&D1,&b.D1),make_pair(&D2,&b.D2)}){
            auto&x=*pair.first;
            for(int j=5;j<countJ;j++)x[j]=x[j]+(*pair.second)[j];
            for(int j=0;j<4;j++)for(int k=0;k<4;k++)x[j+1]=x[j+1]+(1+(j==k))*x[idx(j,k)]*width[k];
            for(int j=0;j<4;j++)x[0]=x[0]+x[j+1]*width[j];
        }
    }
};
// Simultaneous spatial and parameter derivatives up to total order two.
// Partial_i P multiplies the spatial derivative of the previous error.
Errors control(const array<B,3>&m,const Defect&r,const J&A,const J&l,const J&c,B w){
    Errors d,d1;
    auto bound=[&](B f,B den){
        require(den>0,"positive damping");
        return upper(w*(f+B("1e-95"))*B("1.01")/den);
    };
    B C=c[0].norm(),E=bound(r.D[0],m[0]);
    d[0]=E;
    auto den=[&](int i){return lower(m[i]-2*C*w*E);};
    require(den(0)>0&&E*(m[0]-C*w*E)>w*r.D[0],"Riccati comparison");
    B t=l[0].der().norm(),f=c[0].der().norm();
    B e1=bound(r.D1[0]+t*E+f*E*E,den(1));
    B e2=bound(r.D2[0]+l[0].der().der().norm()*E+c[0].der().der().norm()*E*E+
        (2*t+4*f*E+A[0].der().der().norm())*e1+2*C*e1*e1,den(2));
    if(debug)cerr<<"spatial "<<val(E)<<" "<<val(e1)<<" "<<val(e2)<<endl;
    for(int k=1;k<countJ;k++){
        d[k]=r.D[k]+l[k].norm()*E+c[k].norm()*E*E+A[k].norm()*e1;
        if(k<5){
            d[k]=bound(d[k],den(0));
            d1[k]=bound(r.D1[k]+(t+2*f*E+2*C*e1)*d[k]+l[k].der().norm()*E+c[k].der().norm()*E*E+
                (l[k].norm()+2*c[k].norm()*E+A[k].der().norm())*e1+A[k].norm()*e2,den(1));
        }
    }
    for(int i=1;i<5;i++)for(int j=1;j<5;j++){
        int k=idx(i-1,j-1);
        d[k]=d[k]+(l[i].norm()+2*c[i].norm()*E)*d[j]+C*d[i]*d[j]+A[i].norm()*d1[j];
    }
    for(int k=5;k<countJ;k++)d[k]=bound(d[k],den(0));
    return d;
}
B start(const P&);
J validate(int i,const Params&E,const J&z){
    auto& [A,f,b,c]=E;
    J dz;
    for(int k=0;k<countJ;k++)dz[k]=z[k].der();
    J err=f+(b+c*z)*z-A*dz,lin=b+2*c*z;
    P w=weight(i);
    array<B,3> m;
    for(int k=0;k<3;k++)m[k]=positive(A[0]*w.der()+(k*A[0].der()-lin[0])*w);
    auto d=control(m,Defect(err),A,lin,c,w.end());
    if(debug)cerr<<"chart "<<i<<" margin="<<m[0].str(3)<<" endpoint errors "<<d[0].str(3)<<" "<<d[1].str(3)<<" "<<d[5].str(3)<<endl;
    J out;
    for(int k=0;k<countJ;k++)out[k]=inflate(z[k].end(),d[k]);
    if(i==2)require(start(z[0])+d[0]<0,"decay sign");
    return out;
}
void domain(V x,B L,B R){
    auto [H,e,g,s]=x;
    B j=H*H*s;
    B b;arb_nonnegative_part(b.v,(1-s).v);
    require(H>0&&e<-1&&g>0&&U(H,e,g,s)>0,"spectral chart");
    B h=H*(1+sqrt(b));
    require(L>0&&L<h&&h<R&&R>1&&(1+R)*(1+R)+e>0&&
        (1-L)*(1-L)+e<0&&(1-R)*(1-R)+e<0&&R*R-2*H*R+j>0,"radial charts");
}
B dh(const Data&d){
    auto a=d.m[0],r=d.m[1];
    B det=a[0]*r[2]-a[2]*r[0];
    B m=-a[1]/a[0];
    auto second=[&](const J&f){return 2*(f[5].at(0)*m*m+f[6].at(0)*m+f[9].at(0));};
    return (r[0]*second(d.ang)-a[0]*second(d.rad))/det;
}
void signs(const Data&d,const V&x){
    auto a=d.m[0],r=d.m[1];
    B det=a[0]*r[2]-a[2]*r[0];
    B slope=(r[0]*a[3]-a[0]*r[3])/det;
    auto [H,e,g,s]=vars(x);
    J mass2=H*H*U(H,e,g,s);
    B dm=mass2[2].at(0)-a[1]/a[0]*mass2[1].at(0);
    if(debug)cerr<<"slope "<<slope.str(5)<<" curvature "<<dh(d).str(5)<<" mass direction "<<dm.str(5)<<endl;
    require(slope>0&&dh(d)<0&&dm.disjoint_from_zero(),"peak signs");
}
void extremal(){
    Precision p(265);
    V x={B("1.014023615447263427502389568030835389588411290862553051656073223"),
        B("-5.917643951467809554802625296303236317074364679936162861410320338"),
        B("0.07419915730553636728800887013863108665340476298794467181021658540"),1};
    V box=x;
    B rad("1e-40"),R("2.6"),L("1.014");
    for(int j=0;j<3;j++)box[j]=inflate(x[j],rad);
    domain(box,L,R);
    auto v=vars(x),vb=vars(box);
    array<J,3> center,whole;
    for(int i=0;i<3;i++){
        auto E=equation(i,J(coord()),v,J(L),J(R));
        P cache;
        auto y=trial(E,i,array<int,3>{95,675,240}[i],cache);
        center[i]=validate(i,E,y);
        whole[i]=validate(i,equation(i,J(coord()),vb,J(L),J(R)),y);
    }
    Data d(center[0],match(v,center[1],center[2],J(R)));
    Data b(whole[0],match(vb,whole[1],whole[2],J(R)));
    auto s=b.step(d.f);
    signs(b,box);
    for(int j=0;j<3;j++){
        if(debug)cerr<<"step "<<s[j].str(5)<<endl;
        require(abs(s[j])<B("1e-43"),"endpoint interval Newton");
        x[j]=x[j]+s[j];
    }
    auto [H,e,g,t]=x;
    B mass=H*sqrt(U(H,e,g,t));
    require(radius(mass)<B("1e-42"),"mass radius");
    cout<<"endpoint gamma "<<g.canonical(41)<<" mass "<<mass.canonical(41)<<" d2gamma_de2 "<<dh(b).canonical(8)<<endl;
}
}
namespace peak {
struct Series {
    static constexpr int K=12;
    vector<J> x=vector<J>(K+1);
    Series(long i=0){x[0]=i;}
    Series(J j){x[0]=std::move(j);}
    J&operator[](int i){return x[i];}
    const J&operator[](int i)const{return x[i];}
    friend Series operator-(Series a){for(auto &u:a.x)u=-u;return a;}
    friend Series operator+(Series a,const Series&b){for(int i=0;i<=K;i++)a[i]=a[i]+b[i];return a;}
    friend Series operator-(Series a,const Series&b){for(int i=0;i<=K;i++)a[i]=a[i]-b[i];return a;}
    friend Series operator*(const Series&a,const Series&b){
        Series r;J spill;
        auto zero=[](const J&x){for(auto &p:x.c)if(p.len())return false;return true;};
        for(int i=0;i<=K;i++)for(int j=0;j<=K;j++){
            if(zero(a[i])||zero(b[j]))continue;
            if(i+j>K)spill=spill+(a[i]*b[j])*B("0 +/- 1");
            else r[i+j]=r[i+j]+a[i]*b[j];
        }
        r[K]=r[K]+spill;
        return r;
    }
    friend Series operator/(const Series&a,const Series&b){
        Series r;
        for(int k=0;k<K;k++){
            J t=a[k];for(int j=1;j<=k;j++)t=t-b[j]*r[k-j];
            r[k]=t/b[0];
        }
        Series rem=a-b*r;
        J e=rem[K];
        r[K]=e/b.range();
        return r;
    }
    J range()const{
        J a=x[K];
        for(int i=K-1;i>=0;i--)a=x[i]+a*B("0 +/- 1");
        return a;
    }
};
using S=Series;
using Path=array<S,4>;
constexpr int K=S::K;
J dr(const J&z){
    J out;
    for(int k=0;k<countJ;k++)out[k]=z[k].der();
    return out;
}
S tube_approx(int i,const Path&E,int n){
    auto &[A,f,b,c]=E;
    Params E0={A[0],f[0],b[0],c[0]};
    P cache;S z,dz,w;
    z[0]=trial(E0,i,n,cache);dz[0]=dr(z[0]);
    w[0]=b[0]+c[0]*z[0];
    Solver solve(n,A[0][0],b[0][0]+2*c[0][0]*z[0][0]);
    J lin=b[0]+2*c[0]*z[0];
    for(int m=1;m<K;m++){
        J v=b[m],r=f[m];
        for(int j=1;j<=m;j++)v=v+c[j]*z[m-j];
        r=r+v*z[0];
        for(int j=1;j<m;j++)r=r+w[j]*z[m-j];
        for(int j=1;j<=m;j++)r=r-A[j]*dz[m-j];
        J a;
        for(int k=0;k<countJ;k++){
            P t=r[k];
            auto add=[&](int h,int j){t=t+lin[h]*a[j]-A[0][h]*a[j].der();};
            if(k)add(k,0);
            if(k>=5)for(int j=0;j<4;j++)for(int l=0;l<4;l++)if(idx(j,l)==k)add(j+1,l+1);
            a[k]=solve(t);
        }
        z[m]=a;dz[m]=dr(a);w[m]=v+c[0]*a;
    }
    return z;
}
B lowpoly(const P&p){
    P a=p.clean(p.len());
    return lower(positive(a)-(p-a).norm());
}
struct Profile {const char *left,*right;array<const char*,30> coeff;};
struct Segment{
    V X;
    B L,R,k;
    Path v;
    Segment(const Profile& p){
        B l(p.left),h(p.right);
        for(int j=0;j<10;j++)for(int u=0;u<3;u++)v[u][j]=B(p.coeff[3*j+u]);
        v[3][0]=(l+h)/2;v[3][1]=(h-l)/2;
        for(int j=0;j<4;j++){v[j][0][j+1]=1;X[j]=v[j].range().value();}
        P cache;
        auto t=equation(0,J(coord()),Params{v[0][0],v[1][0],v[2][0],v[3][0]},J(0),J(1));
        J a=trial(t,0,30,cache);
        k=mid(-a[2].end()/a[1].end());
        v[0][0][2]=k;
        L=mid(v[0][0].value()*(1+sqrt(1-mid(v[3][0].value()))));
        R=mid(sqrt(-mid(X[1]))+B(".17"));
    }
};
B start(const P&p){
    B x;for(int j=1;j<p.len();j++)x=x+(j%2?-1:1)*p.at(j);return p.at(0)+2*x;
}
struct Dual {
    J a,d;
    Dual(long i=0):a(i){}
    Dual(J x,J y):a(x),d(y){}
    friend Dual operator+(Dual x,const Dual&y){return {x.a+y.a,x.d+y.d};}
    friend Dual operator-(Dual x,const Dual&y){return {x.a-y.a,x.d-y.d};}
    friend Dual operator-(Dual x){return {-x.a,-x.d};}
    friend Dual operator*(const Dual&x,const Dual&y){return {x.a*y.a,x.d*y.a+x.a*y.d};}
    friend Dual operator/(const Dual&x,const Dual&y){J r=x.a/y.a;return {r,(x.d-r*y.d)/y.a};}
};
J shift(const J&y,const V&u){
    J z=y;
    for(int i=0;i<4;i++){
        z[0]=z[0]+y[i+1]*u[i];
        for(int j=0;j<4;j++){
            z[0]=z[0]+y[idx(i,j)]*(u[i]*u[j]);
            z[i+1]=z[i+1]+y[idx(i,j)]*(u[j]*(1+(i==j)));
        }
    }
    return z;
}
J tangent(const J&y,const V&u){
    J z;
    for(int i=0;i<4;i++){
        z[0]=z[0]+y[i+1]*u[i];
        for(int j=0;j<4;j++)z[i+1]=z[i+1]+y[idx(i,j)]*(u[j]*(1+(i==j)));
    }
    return z;
}
struct Tube {S out;J whole;};
Tube chart(Segment &s,int i,int n,V width){
    auto E=equation(i,S(J(coord())),s.v,S(J(s.L)),S(J(s.R)));
    auto &[A,f,b,c]=E;
    S y=tube_approx(i,E,n),dy;
    for(int j=0;j<=K;j++)dy[j]=dr(y[j]);
    S cy=c*y;S lin=b+2*cy;
    S resid=f+(b+cy)*y-A*dy;
    J r=resid.range(),u=lin.range(),C=c.range(),Y=y.range(),Yp=dy.range();
    P w=weight(i);
    array<B,3> m;
    for(int k=0;k<3;k++){
        S dd;
        for(int j=0;j<=K;j++)dd[j][0]=A[j][0]*w.der()+(k*A[j][0].der()-lin[j][0])*w;
        m[k]=lowpoly(dd.range()[0]);
    }
    if(debug)cerr<<"chart "<<i<<" margins "<<val(m[0])<<" "<<val(m[1])<<" "<<val(m[2])<<endl;
    Defect defect(r);
    auto d=control(m,defect,A.range(),u,C,w.end());
    if(debug)cerr<<"errors "<<val(d[0])<<" "<<val(d[1])<<" "<<val(d[2])<<" "<<val(d[9])<<endl;
    S out;
    for(int j=0;j<=K;j++)for(int k=0;k<countJ;k++)out[j][k]=y[j][k].end();
    for(int k=0;k<countJ;k++)out[0][k]=inflate(out[0][k].at(0),d[k]);
    // Extend the quadratic trial in the three transverse directions.
    // The highest defect variation uses a directional third derivative.
    V h=width;
    for(auto &x:h)x=sym(x);
    auto lift=[&](J v){J z=shift(v,h);return Dual(z,tangent(z,h));};
    array<Dual,4> pv;
    for(int j=0;j<4;j++)pv[j]=lift(s.v[j].range());
    auto [ao,fo,bo,co]=equation(i,Dual(J(coord()),0),pv,Dual(J(s.L),0),Dual(J(s.R),0));
    Dual yo=lift(Y);
    auto ro=fo+(bo+co*yo)*yo-ao*lift(Yp),lo=bo+2*co*yo;
    defect.widen(ro.d,width);
    for(int k=0;k<3;k++)m[k]=m[k]-ao.d[0].norm()*w.der().norm()-(lo.d[0].norm()+k*ao.d[0].der().norm())*w.end();
    auto ew=control(m,defect,ao.a,lo.a,co.a,w.end());
    if(debug)cerr<<"box errors "<<val(ew[0])<<" "<<val(ew[1])<<" "<<val(ew[2])<<" "<<val(ew[9])<<endl;
    if(i==2)require(start(yo.a[0])+ew[0]<0,"infinity branch");
    J all=shift(out.range(),h);
    for(int k=0;k<countJ;k++)all[k]=inflate(all[k].at(0),ew[k]);
    return {out,all};
}
Profile profiles[]={
#include "tube.inc"
};
B on(const S&f,int k,B t){
    B x;for(int j=K;j>=0;j--)x=x*t+f[j][k].at(0);return x;
}
B minor(const S&a,const S&b){
    B x;
    for(int i=0;i<=K;i++){
        B y;
        for(int j=max(i-K,0);j<=i;j++)y=y+a[j][1].at(0)*b[i-j][2].at(0)-a[j][2].at(0)*b[i-j][1].at(0);
        x=x+(i?sym(y):y);
    }
    for(int j=0;j<=K;j++)for(int i=K+1-j;i<=K;i++)x=x+sym(a[j][1].at(0)*b[i][2].at(0)-a[j][2].at(0)*b[i][1].at(0));
    return x;
}
string test(int id){
    Precision prec(96);
    Segment s(profiles[id]);
    B eps("1e-8");
    V widths={eps/25,eps,eps/100,0};
    V x=s.X; x[0]=x[0]+sym(widths[0]+abs(s.k)*eps);x[1]=x[1]+sym(eps);x[2]=x[2]+sym(widths[2]);
    B gap;arb_nonnegative_part(gap.v,(1-x[3]).v);
    s.L=lower(x[0]*(1+sqrt(gap)))-B("1e-7");
    if(debug)cerr<<id<<" L "<<s.L.str(7)<<" R "<<s.R.str(7)<<endl;
    domain(x,s.L,s.R);
    auto a=chart(s,0,38,widths),l=chart(s,1,id>=126?200:(id>=114?95:64),widths),r=chart(s,2,56,widths);
    S f=match(s.v,l.out,r.out,S(J(s.R)));
    auto z=s.v;
    Params pv;
    V h=widths;for(auto &u:h)u=sym(u);
    for(int i=0;i<4;i++)pv[i]=shift(z[i].range(),h);
    Data d(a.whole,match(pv,l.whole,r.whole,J(s.R)));
    d.f={a.out.range().value(),f.range().value(),minor(a.out,f)};
    if(debug){
        for(auto &row:d.m){for(auto &u:row)cerr<<u.str(3)<<" ";cerr<<endl;}
        for(auto u:d.f)cerr<<u.str(3)<<" ";
        cerr<<endl;
    }
    auto delta=d.step(d.f);
    if(debug)for(int i=0;i<3;i++)cerr<<"shift "<<delta[i].str(4)<<" ";
    B det=d.m[0][0]*d.m[1][2]-d.m[0][2]*d.m[1][0];
    B slope=(d.m[1][0]*d.m[0][3]-d.m[0][0]*d.m[1][3])/det;
    auto [H,e,g,t]=pv;
    J mass2=H*H*U(H,e,g,t);
    B dm=mass2[2].at(0)-d.m[0][1]/d.m[0][0]*mass2[1].at(0);
    if(debug)cerr<<"slope "<<slope.str(5)<<" curvature "<<dh(d).str(5)<<" mass direction "<<dm.str(5)<<endl;
    require(slope>0&&dh(d)<0&&dm.disjoint_from_zero(),"peak signs");
    for(int i=0;i<3;i++)require(abs(delta[i])<widths[i]/2,"transverse inclusion");
    ostringstream result;
    result<<"peak "<<id<<" "<<profiles[id].left<<" "<<profiles[id].right
          <<" slope "<<slope.canonical(4)<<" curvature "<<dh(d).canonical(6)
          <<" inclusion=inner-half"<<endl;
    return result.str();
}
}
namespace cap {
using B=Arb;
constexpr int N=41;
constexpr long scale=1L<<34;
constexpr struct Entry{int k,i,j,n;} entries[]={
#include "energy.inc"
};
using Vec=array<B,12>;
// Directed fixed-point lower Schur complements on the constrained subspace.
bool pd(const Vec&v){
    long c[12],m[N][N]={},err[N]={};
    for(int k=0;k<12;k++){
        auto q=v[k]*scale;
        if(!(abs(q)<(1L<<42)))return false;
        c[k]=arf_get_si(arb_midref(q.v),ARF_RND_NEAR);
        require(abs(q-c[k])<1,"input quantization");
    }
    for(auto [k,i,j,n]:entries){
        m[i][j]+=c[k]*n;err[i]+=abs(n);if(i!=j)err[j]+=abs(n);
    }
    for(int i=0;i<N;i++)m[i][i]-=err[i];
    for(int k=0;k<N;k++){
        long a=m[k][k];
        if(a<=0||a>(1L<<42))return false;
        for(int i=k+1;i<N;i++)if(abs(m[i][k])>(1L<<42))return false;
        for(int i=k+1;i<N;i++){
            if(!m[i][k])continue;
            for(int j=k+1;j<=i;j++)if(m[j][k]){
                if(abs(m[i][j])>(1L<<42))return false;
                __int128 val=__int128(m[i][k])*m[j][k]/a;
                if(val>(1L<<42)||val<-(1L<<42))return false;
                m[i][j]-=static_cast<long>(val);
            }
            m[i][i]-=N-k;
        }
    }
    return true;
}
constexpr long costs[]={0,101,401,540,401,540,820,1300,1280,660,1280,1300};
void limits(){
    for(int k=1;k<12;k++)for(int s:{1,-1}){
        Vec v;v[0]=B(costs[k])/100;v[k]=s;if(!pd(v)){cerr<<k<<" "<<s<<endl;throw domain_error("operator norm");}
    }
}
struct Jet{
    B x;array<B,3>d,h;
    Jet(long a=0):x(a){}
    Jet(B a):x(a){}
    Jet(B a,int i):x(a){d[i]=1;}
    friend Jet operator+(Jet a,const Jet&b){
        a.x=a.x+b.x;
        for(int i=0;i<3;i++){a.d[i]=a.d[i]+b.d[i];a.h[i]=a.h[i]+b.h[i];}return a;
    }
    friend Jet operator-(Jet a,const Jet&b){
        a.x=a.x-b.x;
        for(int i=0;i<3;i++){a.d[i]=a.d[i]-b.d[i];a.h[i]=a.h[i]-b.h[i];}return a;
    }
    friend Jet operator*(const Jet&a,const Jet&b){
        Jet r(a.x*b.x);
        for(int i=0;i<3;i++){
            r.d[i]=a.d[i]*b.x+a.x*b.d[i];
            r.h[i]=a.h[i]*b.x+2*a.d[i]*b.d[i]+a.x*b.h[i];
        }return r;
    }
    Jet compose(B y,B p,B q)const{
        Jet r(y);for(int i=0;i<3;i++){r.d[i]=d[i]*p;r.h[i]=h[i]*p+d[i]*d[i]*q;}return r;
    }
    friend Jet inv(const Jet&a){B t=1/a.x;return a.compose(t,-t*t,2*t*t*t);}
    friend Jet root(const Jet&a){B t=sqrt(a.x);return a.compose(t,1/(2*t),-1/(4*t*a.x));}
    friend Jet sn(const Jet&a){B s,c;arb_sin_cos(s.v,c.v,a.x.v,precision);return a.compose(s,c,-s);}
    friend Jet cs(const Jet&a){B s,c;arb_sin_cos(s.v,c.v,a.x.v,precision);return a.compose(c,-s,-c);}
};
B inv(B a){return 1/a;}
B root(B a){return sqrt(a);}
B sn(B a){B b;arb_sin(b.v,a.v,precision);return b;}
B cs(B a){B b;arb_cos(b.v,a.v,precision);return b;}
template<class T>array<T,12> coeff(T k,T t,T y){
    T a=T(pi()/2)*y,x=k*sn(a),w=k*cs(a),z=(1-k)*t,K=k*k,X=x*x;
    T u=(1+K-z*z)*T(B(1)/2),s=1+X,A=s*(1+K)+2*u*w*w;
    T i=inv(A),j=inv(s),g=root(i),l=u*u*i*g*j;
    T v=w*w*z*z*i,h=0-w*z*(1+K)*i,alpha=z*root(s)*g;
    T q=alpha*u*u*u*j*j*j*T(B(1000000)/1101896),E=q*(1-3*X),H=q*x*(X-3);
    return {0,alpha*T(B(1101896)/1000000),l*((1+K)*(1+K)*(1-X)-4*u*w*w),
        0-l*w*z*(3+K+X*(1-K)),0-2*l*z*x*w*(1+K),2*l*w*w*x*z*z,E,E*v,E*h,H,H*v,H*h};
}
using Box=array<B,3>;
thread_local int nodes;
long visit(Box c,Box r,int depth){
    if(++nodes>150000||depth>64)throw domain_error("geometry budget");
    auto f=coeff(Jet(inflate(c[0],r[0]),0),Jet(inflate(c[1],r[1]),1),Jet(inflate(c[2],r[2]),2));
    Box D;int split=0;
    for(int i=0;i<3;i++){
        for(int j=1;j<12;j++)D[i]=D[i]+costs[j]*abs(f[j].h[i]);
        D[i]=upper(D[i]*r[i]*r[i]/200);
        if(D[i]>D[split])split=i;
    }
    B margin=B("1.1744528")-D[0]-D[1]-D[2];
    bool good=margin>B(".6");
    for(int k=0;k<8&&good;k++){
        Box x;for(int i=0;i<3;i++)x[i]=c[i]+((k>>i)&1?1:-1)*r[i];
        auto v=coeff(x[0],x[1],x[2]);v[0]=-margin;
        for(auto &u:v)u=-u;
        good=pd(v);
    }
    if(good)return 1;
    r[split]=r[split]/2;
    auto d=c;d[split]=d[split]+r[split];c[split]=c[split]-r[split];
    long left=visit(c,r,depth+1);
    return left+visit(d,r,depth+1);
}
long shard(int id){
    Precision p(80);nodes=0;
    Box c,r;
    for(int i=0;i<3;i++){
        int n=i==0?16:(i==1?4:2);
        r[i]=B(1)/(2*n);c[i]=(2*(id%n)+1)*r[i];id/=n;
    }
    return visit(c,r,0);
}
}
namespace cap {
void witness(){
    long x[N]={24618831,0,829384,10006623,0,22290228,20481536,18517254,0,0,-606819,10837200,9359776,0,0,0,0,2153321,1765174,0,0,0,255074,32462332,31858052,31280803,0,0,-127546,7760568,7260186,0,900370,-783889,-2447644,0,0,1142537,4114971,3667416,0};
    Vec v;
    for(auto [k,i,j,n]:entries)v[k]=v[k]+B(x[i])*x[j]*n*(i==j?1:2);
    auto c=coeff(B(".5851005964749818"),B(1),B(0));
    B z,a=c[1]*v[1],b;
    for(int k=2;k<6;k++)z=z+c[k]*v[k];
    for(int k=6;k<12;k++)b=b+c[k]*v[k];
    require(v[0]>0&&a>0&&b>0&&(z+2*sqrt(a*b))/(2*v[0])>B(".58722635"),"constant-shift obstruction");
}
}
#include "spherical.inc"
namespace peak {
void joins(){
    Precision p(120);
    require(size(profiles)==131,"slab count");
    for(int i=0;i<131;i++){
        auto &q=profiles[i];Segment s(q);
        require(B(q.left)<B(q.right),"order");
        auto includes=[&](B H,B e,B g,int side){
            auto u=H-on(s.v[0],0,side),v=e-on(s.v[1],0,side),w=g-on(s.v[2],0,side);
            require(abs(u-s.k*v)<B("4e-10")&&abs(v)<B("1e-8")&&abs(w)<B("1e-10"),"anchor");
        };
        if(i){
            auto &prev=profiles[i-1];
            require(string(q.left)==prev.right,"gap");
            Segment u(prev);
            auto v=on(u.v[1],0,1)-on(s.v[1],0,-1);
            require(abs(v)<B("4e-9")&&abs(on(u.v[2],0,1)-on(s.v[2],0,-1))<B("4e-11")&&
                abs(on(u.v[0],0,1)-on(s.v[0],0,-1)-s.k*v)+abs(u.k-s.k)*B("5e-9")<B("1.9e-10"),"overlap");
        }else{
            require(string(q.left)=="0","left endpoint");
            B mu=inflate(B(global::center),B("1e-50")),g=inflate(B(global::growth),B("1e-48"));
            B H=mu*mu/(2*g),e=(mu*mu-2*H*H-6*g*H)/(3*mu*mu);
            includes(H,e,g,-1);
        }
        if(i==130){
            require(string(q.right)=="1","right endpoint");
            includes(inflate(B("1.014023615447263427502389568030835389588411290862553051656073223"),B("1e-40")),
                inflate(B("-5.917643951467809554802625296303236317074364679936162861410320338"),B("1e-40")),
                inflate(B("0.07419915730553636728800887013863108665340476298794467181021658540"),B("1e-40")),1);
        }
    }
    cout<<"joins 130/130 anchors 2/2"<<endl;
}
}
int main(int argc,char**argv){
    try{
        require(argc==2,"shard index");
        int id=stoi(argv[1]);
        require(id>=0&&id<34,"shard range");
        if(id==33){
            cap::limits();cap::witness();peak::joins();
            cout<<"constant-shift floor 0.58722635 upper 0.58722640"<<endl;
#include "spherical_bounds.inc"
            peak::extremal();
        }else{
            long n=0;
            for(int i=id;i<128;i+=33)n+=cap::shard(i);
            cout<<"geometry "<<id<<" leaves "<<n<<endl;
            if(id<4)global::run(id);
            auto rows=parallel_for_deterministic(id<32?4:3,4,[id](size_t k){return peak::test(id+33*int(k));});
            for(auto &row:rows)cout<<row;
        }
    }catch(const exception &e){cerr<<e.what()<<endl;return 1;}
    flint_cleanup();return 0;
}
