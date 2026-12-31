#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <array>
#include <algorithm>
#include <vector>
#include <string>
#include <stdexcept>
#include <cmath>
using namespace std;
inline int prec=256;
#define CHECK(test) do{if(!(test))throw runtime_error(string(__FILE__)+" "+to_string(__LINE__)+" " #test);}while(0)
struct R {
 arb_t v;
 R(){arb_init(v);}
 R(long n):R(){arb_set_si(v,n);}
 R(const R& b):R(){arb_set(v,b.v);}
 R(R&& b) noexcept:R(){arb_swap(v,b.v);}
 R& operator=(R b){arb_swap(v,b.v);return *this;}
 ~R(){arb_clear(v);}
 string str(int n=25)const{char*p=arb_get_str(v,n,0);string s(p);flint_free(p);return s;}
 double dbl()const{return arf_get_d(arb_midref(v),ARF_RND_NEAR);}
};
R pi(){R a;arb_const_pi(a.v,prec);return a;}
R mid(const R& x){R a;arb_get_mid_arb(a.v,x.v);return a;}
R up(const R& x){R a;arb_get_abs_ubound_arf(arb_midref(a.v),x.v,prec);return a;}
R lo(const R& x){R a;arb_get_lbound_arf(arb_midref(a.v),x.v,prec);return a;}
R rad(const R& x){R a;arb_get_rad_arb(a.v,x.v);return a;}
R err(R a,const R& e){arb_add_error(a.v,e.v);return a;}
bool operator<(const R&a,const R&b){return arb_lt(a.v,b.v);}
bool operator>(const R&a,const R&b){return b<a;}
#define RB(op,f) R operator op(const R&a,const R&b){R c;arb_##f(c.v,a.v,b.v,prec);return c;}
#define RI(op) R operator op(const R&a,int b){return a op R(b);} R operator op(int a,const R&b){return R(a) op b;}
RB(+,add) RB(-,sub) RB(*,mul) RB(/,div)
RI(+) RI(-) RI(*) RI(/)
R operator-(const R&a){R c;arb_neg(c.v,a.v);return c;}
R sq(const R&a){R c;arb_sqr(c.v,a.v,prec);return c;}
R pw(const R&a,int n){R c;arb_pow_ui(c.v,a.v,n,prec);return c;}
#define RU(f) R f(const R&a){R c;arb_##f(c.v,a.v,prec);return c;}
RU(exp) RU(log) RU(sqrt) RU(sinh) RU(coth)
R rat(long n,long d){return R(n)/d;}
R dec(const char*s){R c;CHECK(!arb_set_str(c.v,s,prec));return c;}
struct Z {
 acb_t v;
 Z(){acb_init(v);}
 Z(long n):Z(){acb_set_si(v,n);}
 explicit Z(const R&r):Z(){acb_set_arb(v,r.v);}
 Z(const R&r,const R&i):Z(){acb_set_arb_arb(v,r.v,i.v);}
 Z(const Z&b):Z(){acb_set(v,b.v);}
 Z(Z&&b) noexcept:Z(){acb_swap(v,b.v);}
 Z& operator=(Z b){acb_swap(v,b.v);return *this;}
 ~Z(){acb_clear(v);}
 R re()const{R a;acb_get_real(a.v,v);return a;}
 R im()const{R a;acb_get_imag(a.v,v);return a;}
};
#define ZB(op,f) Z operator op(const Z&a,const Z&b){Z c;acb_##f(c.v,a.v,b.v,prec);return c;} \
Z operator op(const Z&a,const R&b){Z c;acb_##f##_arb(c.v,a.v,b.v,prec);return c;} \
Z operator op(const Z&a,int b){return a op R(b);} \
Z operator op(const R&a,const Z&b){return Z(a) op b;} \
Z operator op(int a,const Z&b){return Z(a) op b;}
ZB(+,add) ZB(-,sub) ZB(*,mul) ZB(/,div)
Z operator-(const Z&a){Z c;acb_neg(c.v,a.v);return c;}
Z conj(const Z&a){Z c;acb_conj(c.v,a.v);return c;}
Z exp(const Z&a){Z c;acb_exp(c.v,a.v,prec);return c;}
Z sq(const Z&a){Z c;acb_sqr(c.v,a.v,prec);return c;}
R norm2(const Z&a){return sq(a.re())+sq(a.im());}
R magZ(const Z&a){R b;acb_abs(b.v,a.v,prec);return b;}
R up(const Z&a){return up(magZ(a));}
Z err(const Z&z,const R&e){return Z(err(z.re(),e),err(z.im(),e));}
R mx(const R&a,const R&b){R r;arb_max(r.v,a.v,b.v,prec);return r;}
using V=array<Z,2>;
Z det(const V&a,const V&b){return a[0]*b[1]-a[1]*b[0];}
void record(string label,const R&r){CHECK(arb_is_finite(r.v));cout<<label<<" "<<r.str(32)<<endl;}
