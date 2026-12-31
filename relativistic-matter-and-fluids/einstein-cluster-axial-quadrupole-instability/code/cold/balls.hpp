// All decisions are strict ball comparisons, including bisection and tails.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <cstdio>
#include <cstdlib>
constexpr slong prec=640;
struct B {
    arb_t t;
    B(slong n=0){arb_init(t);arb_set_si(t,n);}
    B(const B& v){arb_init(t);arb_set(t,v.t);}
    B& operator=(const B& v){arb_set(t,v.t);return *this;}
    ~B(){arb_clear(t);}
};
#define BIN(op,fn) B operator op(const B& a,const B& b){B c;fn(c.t,a.t,b.t,prec);return c;}
BIN(+,arb_add)
BIN(-,arb_sub)
BIN(*,arb_mul)
BIN(/,arb_div)
bool operator<(const B& a,const B& b){return arb_lt(a.t,b.t);}
bool operator>(const B& a,const B& b){return b<a;}
void check(bool yes,const char* why){if(!yes){std::fprintf(stderr,"unproved: %s\n",why);std::exit(2);}}
B sq(const B& a){return a*a;}
B root(const B& a){check(0<a,"sqrt"); B b;arb_sqrt(b.t,a.t,prec);return b;}
B expBall(B x){B y;arb_exp(y.t,x.t,prec);return y;}
// Real positive matching, independent of the lapse integration and of any radial mesh for the mode.
B span(const B& lo,const B& hi){ B z; arb_union(z.t,lo.t,hi.t,prec);return z; }
struct Jet { B v,g; Jet(B x,B y=0):v(x),g(y){} Jet(slong n):v(n),g(0){} };
Jet operator+(const Jet&a,const Jet&b){return {a.v+b.v,a.g+b.g};}
Jet operator-(const Jet&a,const Jet&b){return {a.v-b.v,a.g-b.g};}
Jet operator*(const Jet&a,const Jet&b){return {a.v*b.v,a.g*b.v+a.v*b.g};}
Jet operator/(const Jet&a,const Jet&b){B z=a.v/b.v;return {z,(a.g-z*b.g)/b.v};}
#include <flint/acb.h>
struct Z {
    acb_t z;
    Z(slong n=0){acb_init(z);acb_set_si(z,n);}
    Z(const B& u,const B& v=0){acb_init(z);acb_set_arb_arb(z,u.t,v.t);}
    Z(const Z& v){acb_init(z);acb_set(z,v.z);}
    Z& operator=(const Z& v){acb_set(z,v.z);return *this;}
    ~Z(){acb_clear(z);}
    B re()const{B u;acb_get_real(u.t,z);return u;}
    B im()const{B u;acb_get_imag(u.t,z);return u;}
};
#define ZBIN(op,fn) Z operator op(const Z& a,const Z& b){Z c;fn(c.z,a.z,b.z,prec);return c;}
ZBIN(+,acb_add)
ZBIN(-,acb_sub)
ZBIN(*,acb_mul)
ZBIN(/,acb_div)
B absolute(const B& u){B v; arb_abs(v.t,u.t);return v;}
B nonneg(B x){B y;arb_max(y.t,x.t,B(0).t,prec);return y;}
B larger(B x,B y){B z;arb_max(z.t,x.t,y.t,prec);return z;}
