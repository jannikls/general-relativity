// Scalar enclosure primitives and the specialized flow.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <array>
#include <vector>
#include <string>
#include <iostream>
#include <algorithm>
#include <fstream>
#include <stdexcept>
#include <cmath>
using namespace std;
long prec;
void check(bool b,string msg){if(!b)throw runtime_error(msg);}
struct A{
    arb_t t;
    A(long n=0){arb_init(t);arb_set_si(t,n);}
    A(const A& u){arb_init(t);arb_set(t,u.t);}
    A& operator=(const A& u){arb_set(t,u.t);return *this;}
    ~A(){arb_clear(t);}
    double val()const{return arf_get_d(arb_midref(t),ARF_RND_NEAR);}
};
A dec(string s){A a;check(!arb_set_str(a.t,s.c_str(),prec),"parse");return a;}
A dbl(double d){A a;arb_set_d(a.t,d);return a;}
A pow2(int k){A a=1;arb_mul_2exp_si(a.t,a.t,k);return a;}
A pi2(){A a;arb_const_pi(a.t,prec);arb_sqr(a.t,a.t,prec);return a;}
string str(const A& a,int n=28){char *p=arb_get_str(a.t,n,0);string s(p);flint_free(p);return s;}
A operator+(A a,const A& b){arb_add(a.t,a.t,b.t,prec);return a;}
A operator-(A a,const A& b){arb_sub(a.t,a.t,b.t,prec);return a;}
A operator-(A a){arb_neg(a.t,a.t);return a;}
A operator*(A a,const A& b){arb_mul(a.t,a.t,b.t,prec);return a;}
A operator/(A a,const A& b){check(!arb_contains_zero(b.t),"denominator");arb_div(a.t,a.t,b.t,prec);return a;}
bool operator<(const A& a,const A& b){return arb_lt(a.t,b.t);}
void mac(A& a,const A& b,const A& c){arb_addmul(a.t,b.t,c.t,prec);}
A inflate(A a,const A& b){arb_add_error(a.t,b.t);return a;}
A band(A a,A b){return inflate((a+b)/2,(b-a)/2);}
A up(const A& a){A z;check(arb_is_finite(a.t),"nonfinite");arb_get_ubound_arf(arb_midref(z.t),a.t,prec);return z;}
A mid(const A& a){A z;arb_get_mid_arb(z.t,a.t);return z;}
A norm(A a){arb_abs(a.t,a.t);return up(a);}
A radius(const A& a){A z;arb_get_rad_arb(z.t,a.t);return z;}
A root(A a){check(0<a,"sqrt");arb_sqrt(a.t,a.t,prec);return a;}
A ex(A a){arb_exp(a.t,a.t,prec);return a;}
A powr(A a,A b){arb_pow(a.t,a.t,b.t,prec);return a;}
A a0(){return A(18)/13;}
using State=array<A,3>;
struct Jet{
    A f,d,s; // value, first and second derivatives
    Jet(long n=0):f(n){}
    Jet(A a,A b=0,A c=0):f(a),d(b),s(c){}
};
Jet operator+(Jet a,Jet b){return {a.f+b.f,a.d+b.d,a.s+b.s};}
Jet operator-(Jet a,Jet b){return {a.f-b.f,a.d-b.d,a.s-b.s};}
Jet operator*(Jet a,Jet b){return {a.f*b.f,a.d*b.f+a.f*b.d,a.s*b.f+2*a.d*b.d+a.f*b.s};}
Jet operator/(Jet a,Jet b){A x=a.f/b.f,y=(a.d-x*b.d)/b.f;return {x,y,(a.s-x*b.s-2*y*b.d)/b.f};}
// k may have one of its simple zeros removed. No division in this constructor.
template<class X>struct Flow{
    X t,s,k,u,v,L,D,b,c,f,g,l,m;
    Flow(X r,X h,X p,X q,int fixed=0){
        b=(6+r)/2;c=(6-5*r)/2;D=(3*r-6)*(3*r-6)/4;
        t=3*h+b*p;s=2*h+c*p+D*q;
        f=5*(2*r+6)*(126+54*r-2*r*r)/6912;
        g=10*r*(2*r+6)*(r/2-3)*(0-4*r-6)/6912;
        l=(42+2*r)/384;m=(378-156*r-41*r*r/2)/768;
        k=(fixed==1?X(1):r)*(fixed==2?X(13):13*r-18)*(fixed==6?X(1):r-6)/768;
        u=f*p-g*q;v=l*p+m*q;L=4*h-2*r*p;
    }
    X rhs()const{return (v+(u/t-L)*s)/k;}
    X lam()const{return (m+D*(u/t-L)-g*s/t)/k;}
    State jac(A r)const{
        A b0=u/t-L;
        return {((0-4-3*u/(t*t))*s+2*b0)/k,(l+(2*r+(f-b*u/t)/t)*s+c*b0)/k,lam()};
    }
};
using F=Flow<A>;
F field(A r,State y,int c=0){return F(r,y[0],y[1],y[2],c);}
Flow<Jet> along(A r,State y,A z,int c){return Flow<Jet>({r,1},{y[0],y[1],y[2]},{y[1],y[2],z},{y[2],z},c);}
A qroot(A r,A h,A p,int c){
    F f(r,h,p,0,c);
    A m=f.m+f.D*(f.u/f.t-f.L)-f.g*f.s/f.t,b=f.k*f.rhs();
    if(c!=2)return -b/m;
    A u=-f.g*f.D/f.t;
    return (-m-root(m*m-4*u*b))/(2*u);
}
A qr(A r){return (17*r-6)*2/(27*(r-2)*(r-2));}
A velocity(A r,State y){return (7*y[1]+(6+r)*y[2])/2;}
A beta(A r){
    F f(r,0,1,qr(r));return f.D*f.u/(f.k*(7+(6+r)*qr(r))/2);
}
void near(A x,string s,string tol){check(norm(x-dec(s))<dec(tol),"mismatch "+str(x)+" near "+s);}
