// Rectangular Arb enclosures with interval first derivatives. No floating decisions.
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <cstdlib>
#include <charconv>
#include <cstring>
#include <cstdio>
#include <vector>
#include <thread>
#include <atomic>
using namespace std;
static slong bits;
struct B {
    arb_t v;
    B(long n=0){ arb_init(v); arb_set_si(v,n); }
    B(const B& a){arb_init(v);arb_set(v,a.v);}
    B(B&& a){arb_init(v);arb_swap(v,a.v);}
    B& operator=(B a){arb_swap(v,a.v);return *this;}
    ~B(){arb_clear(v);}
    bool pos()const{return arb_is_positive(v);}
    void print()const{arb_printn(v,16,0);}
};
#define BIN(OP,F) B operator OP(const B&a,const B&b){B z;F(z.v,a.v,b.v,bits);return z;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
B root(const B& a){B z;arb_sqrt(z.v,a.v,bits);return z;}
B logb_(const B& a){B z;arb_log(z.v,a.v,bits);return z;}
B expb_(const B& a){B z;arb_exp(z.v,a.v,bits);return z;}
B pm(const B& a){B z;arb_add_error(z.v,a.v);return z;}
B rad(const B& a){B z;arb_get_rad_arb(z.v,a.v);return z;}
B low(const B& a){B z;arb_get_lbound_arf(arb_midref(z.v),a.v,bits);return z;}
B lesser(const B&a,const B&b){B z;arb_min(z.v,a.v,b.v,bits);return z;}
// c = centre value; v = whole rectangle; t = d/dt; u = d/du where u=x^2.
struct D {
    B c,v,t,u;
    D(long a=0):c(a),v(a){}
    D(const B&a):c(a),v(a){}
    D(B C,B V,B T,B U):c(std::move(C)),v(std::move(V)),t(std::move(T)),u(std::move(U)){}
};
D operator+(const D&a,const D&b){return {a.c+b.c,a.v+b.v,a.t+b.t,a.u+b.u};}
D operator-(const D&a,const D&b){return {a.c-b.c,a.v-b.v,a.t-b.t,a.u-b.u};}
D operator*(const D&a,const D&b){return {a.c*b.c,a.v*b.v,a.t*b.v+a.v*b.t,a.u*b.v+a.v*b.u};}
D operator/(const D&a,const D&b){B v=a.v/b.v;return {a.c/b.c,v,(a.t-v*b.t)/b.v,(a.u-v*b.u)/b.v};}
template<class T>T sq(const T& a){return a*a;}
D pw(D a,int n){D z=1;while(n){if(n%2)z=z*a;n/=2;if(n)a=a*a;}return z;}
D geom(const D& a,int n){if(n==1)return 1;if(n%2)return 1+a*geom(a,n-1);return (1+pw(a,n/2))*geom(a,n/2);}
D cell(int i,int n,bool time){B c=B(2*i+1)/(2*n);return {c,c+pm(B(1)/(2*n)),B(time),B(!time)};}
struct Profile{ D t,b,L,R,j,s,Y,focus,jd,sd,yd; };
// New family. Here L = d(affine parameter)/dt, NOT normalized to length 1.
// focus = 2(A/L-independent factor)/R, derivatives jd etc. divided by t(1-t).
Profile fresh(D t){
    D b=1-t,P=geom(b,60),T=t*b;
    D C=(D(root(2))-D(B(10001)/10000))*15/8;
    D R=D(B(10001)/10000)+C*t*(1-sq(t)*2/3+pw(t,4)/5);
    D L=D(B(1)/100)+t*(1-pw(b,60));
    D focus=2*C*(4*(1+t)+b*sq(1+t)*(P+60*pw(b,59))/L)/R;
    D s=t*(2-t)-2*t*pw(b,60);
    D sd=2*(geom(b,58)+61*pw(b,58));
    return {t,b,L,R,sq(t)*(3-2*t),s,1-pw(b,21)*(1+21*t),focus,6,sd,462*pw(b,19)};
}
// COMPARISON with the exact polynomial primitive int R^2 ds.
D primitive(D t){
    D C=(D(root(2))-1)*9/7;
    int p[4]={0,1,8,9};D a[4]={1,C,0-C,C*7/9};
    D y=0;
    for(int i=0;i<4;i++)for(int k=0;k<4;k++){
        int n=p[i]+p[k]+5;
        y=y+30*a[i]*a[k]*pw(t,n)*(D(1)/n-t/(n+1));
    }
    return y;
}
Profile report(D t){
    D b=1-t,C=(D(root(2))-1)*9/7;
    D R=1+C*(t-pw(t,8)+pw(t,9)*7/9);
    return {t,b,1,R,pw(t,11)*(12-11*t),pw(t,5)*(6-5*t),primitive(t),112*C/R,132*pw(t,7),30*t,30*t*sq(R)};
}
struct Result{B lower,q;int bad=0;};
Result strip(const vector<Profile>& cells,D u,int nx,bool old,bool negative){
    int nt=(int)cells.size();
    D q=1/(1+u),z=(1-u)*q;
    D alpha=old?D(1):(-509077-248330*u+160814*sq(u)-52891*pw(u,3)+10457*pw(u,4))/1000000;
    D da=old?D(0):(-248330+321628*u-158673*sq(u)+41828*pw(u,3))/1000000;
    D U=(3-15*u-3*sq(u)-pw(u,3))*pw(q,3);
    D V=((3-15*u+5*sq(u)+7*pw(u,3))*(1+u)-6*u*(3-5*u+sq(u)+pw(u,3)))*pw(q,4);
    D H2=2-8*sq(q)+32*u*pw(q,3);
    D gu=(1-u)*u*sq(3+u)*pw(q,4),gp=16*(1-u)*pw(q,4);
    D ax=2*u*(1-u)*(3+u)*sq(q)*da;
    B mid=0,slope=0,lo=100000;
    for(auto &p:cells){
        D g=1+p.s*z,R2=sq(p.R),R4=sq(R2),T=p.t*p.b;
        // New: G_kk L^2 = T Q. Old: G_kk = t^6 b Q.
        D h=old?p.b:T;
        D Q=p.focus-h*sq(p.sd*z/g)/2;
        if(!Q.v.pos())return {0,0,1};
        lo=lesser(lo,low(Q.v));
        D base=1-p.s*H2/2-(gu*g*sq(alpha*p.Y)+gp*sq(p.j)/g)/R4
               +p.Y/R2*((U+p.s*V)*alpha+g*ax);
        D cost=h*(gp*sq(p.jd)/(g*R4)+gu*g*sq(alpha*p.yd/R2-p.sd/g))/(2*Q);
        D I=p.L*(base-cost);
        // Linear t term integrates to zero; remainder bounded by rad(I.t) times mean |t-tc|.
        mid=mid+I.c+pm(rad(I.t)/(4*nt));
        slope=slope+I.u;
    }
    B integral=mid/nt+pm(slope/(2*nx*nt));
    B m;
    if(old){
        B C=(root(2)-1)*9/7;
        B f=primitive(1).c/4*(logb_(1+u.v)-2*q.v+2)+logb_(1+u.v)/2;
        m=integral+B(negative?0:3)/5/C-expb_(f)*q.v/5;
    }else{
        // Drop the nonnegative Schwarzschild term. alpha is negative,
        // hence e^{-F} <= sqrt(2); target b=1/10000.
        m=integral-4*root(2)/10000;
    }
    if(negative)m=B(0)-m;
    return {low(m),lo,(!arb_is_finite(m.v)||!arb_is_finite(lo.v))?2:0};
}
bool run(bool old,int nx,int nt,int jobs){
    vector<Profile> cells;
    for(int i=0;i<nt;i++){ D t=cell(i,nt,true);cells.push_back(old?report(t):fresh(t)); }
    vector<Result> res(nx);
    atomic<int> next{0};
    auto work=[&](){
        for(;;){int i=next++;if(i>=nx)break;res[i]=strip(cells,cell(i,nx,false),nx,old,false);}
        flint_cleanup();
    };
    vector<thread> pool;
    for(int i=1;i<jobs;i++)pool.emplace_back(work);
    work();for(auto&th:pool)th.join();
    B m=10000,q=10000;int which=-1;
    for(int i=0;i<nx;i++){
        if(res[i].bad){printf("FAIL rectangle strip %d code %d\n",i,res[i].bad);return false;}
        if((m-res[i].lower).pos())which=i;
        m=lesser(m,res[i].lower);q=lesser(q,res[i].q);
    }
    bool ok=(m-(old?B(169)/1000:B(1579512)/100000000)).pos()&&
            (q-(old?B(723)/1000:B(876)/100)).pos();
    printf("%s %s m_lower=",old?"COMPARISON M=1/10,1/5":"NEW M=1/10,1/5,1/2",ok?"PASS":"FAIL");m.print();
    printf(" Q_lower=");q.print();printf(" strip=%d\n",which);
    if(old){
        auto r=strip(cells,D(B(1)/4),nx,true,true);
        bool failcase=!r.bad&&(r.lower-B(93)/100).pos();
        printf("COMPARISON M=1/2 u=1/4 %s minus_m_lower=",failcase?"REJECT":"UNRESOLVED");r.lower.print();puts("");
        ok=ok&&failcase;
    }
    fflush(stdout); return ok;
}
template<class T> bool integer(const char *s,T& v){
    const char *end=s+std::strlen(s);
    auto r=std::from_chars(s,end,v);
    return r.ec==std::errc{} && r.ptr==end;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    int nx,nt,jobs;
    if(!integer(argv[1],bits)||!integer(argv[2],nx)||
       !integer(argv[3],nt)||!integer(argv[4],jobs))return 2;
    if((bits!=256&&bits!=512)||nx<1||nt<1||nx>10000||nt>10000||jobs<1||jobs>4)return 2;
    flint_set_num_threads(1);
    printf("FLINT %s bits=%ld u_cells=%d t_cells=%d workers=%d\n",flint_version,bits,nx,nt,jobs);
    bool a=run(false,nx,nt,jobs),b=run(true,nx,nt,jobs);
    flint_cleanup_master();return a&&b?0:1;
}
