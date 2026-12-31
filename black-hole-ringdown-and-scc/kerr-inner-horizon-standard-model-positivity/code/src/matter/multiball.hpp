// Interval arithmetic, including an interval at 956.
#pragma once
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb.h>
#include <vector>
#include <algorithm>
#include <iostream>
#include <array>
#include <string>
#include <cmath>
#include <stdexcept>
using namespace std;
thread_local int bits; int basebits;
#define require(cond) do{if(!(cond))throw runtime_error(string(__FILE__)+":"+to_string(__LINE__)+" " #cond);}while(false)
struct B {
 arb_t x;
 B(){arb_init(x);}
 B(int k):B(){arb_set_si(x,k);}
 B(const B& z):B(){arb_set(x,z.x);}
 B(B&& z) noexcept:B(){arb_swap(x,z.x);}
 ~B(){arb_clear(x);}
 B& operator=(B z){arb_swap(x,z.x);return *this;}
 double guess()const{return arf_get_d(arb_midref(x),ARF_RND_NEAR);}
 string str(int n=18)const{require(arb_is_finite(x));char *t=arb_get_str(x,n,0);string s(t);flint_free(t);return s;}
};
B decimal(const char*s){B z;require(!arb_set_str(z.x,s,bits));return z;}
B PI(){B z;arb_const_pi(z.x,bits);return z;}
B center(const B&a){B z;arb_get_mid_arb(z.x,a.x);return z;}
B radius(const B&a){B z;arb_get_rad_arb(z.x,a.x);return z;}
B upper(const B&a){B z;arb_get_ubound_arf(arb_midref(z.x),a.x,bits);return z;}
B lower(const B&a){B z;arb_get_lbound_arf(arb_midref(z.x),a.x,bits);return z;}
B bound(const B&a){B z;arb_get_abs_ubound_arf(arb_midref(z.x),a.x,bits);return z;}
B inflate(B z,const B&r){arb_add_error(z.x,r.x);return z;}
bool operator<(const B&a,const B&b){return arb_lt(a.x,b.x);}
bool operator>(const B&a,const B&b){return b<a;}
bool has0(const B&a){return arb_contains_zero(a.x);}
B powi(const B&a,unsigned n){B z;arb_pow_ui(z.x,a.x,n,bits);return z;}
B operator-(const B&a){B z;arb_neg(z.x,a.x);return z;}
#define REAL1(f) B f(const B&a){B z;arb_##f(z.x,a.x,bits);return z;}
REAL1(sqrt) REAL1(sqr) REAL1(log) REAL1(exp) REAL1(sinh) REAL1(cosh) REAL1(tanh) REAL1(coth) REAL1(expm1) REAL1(lgamma)
#define REAL2(op,f) B operator op(const B&a,const B&b){B z;arb_##f(z.x,a.x,b.x,bits);return z;}
REAL2(+,add) REAL2(-,sub) REAL2(*,mul) REAL2(/,div)
B large(const B&a,const B&b){B z;arb_max(z.x,a.x,b.x,bits);return z;}
B small(const B&a,const B&b){B z;arb_min(z.x,a.x,b.x,bits);return z;}
struct C {
 acb_t x;
 C(){acb_init(x);}
 explicit C(const B&a):C(){acb_set_arb(x,a.x);}
 C(const B&a,const B&b):C(){acb_set_arb_arb(x,a.x,b.x);}
 C(const C& z):C(){acb_set(x,z.x);}
 C(C&& z) noexcept:C(){acb_swap(x,z.x);}
 ~C(){acb_clear(x);}
 C& operator=(C z){acb_swap(x,z.x);return *this;}
 B real()const{B z;acb_get_real(z.x,x);return z;}
 B imag()const{B z;acb_get_imag(z.x,x);return z;}
};
#define CPLX(op,f) C operator op(const C&a,const C&b){C z;acb_##f(z.x,a.x,b.x,bits);return z;} \
C operator op(const C&a,const B&b){C z;acb_##f##_arb(z.x,a.x,b.x,bits);return z;} \
C operator op(const B&a,const C&b){return C(a) op b;}
CPLX(+,add) CPLX(-,sub) CPLX(*,mul) CPLX(/,div)
C operator-(const C&a){C z;acb_neg(z.x,a.x);return z;}
C conj(const C&a){C z;acb_conj(z.x,a.x);return z;}
C exp(const C&a){C z;acb_exp(z.x,a.x,bits);return z;}
C sqr(const C&a){C z;acb_sqr(z.x,a.x,bits);return z;}
B norm(const C&a){return sqr(a.real())+sqr(a.imag());}
B mag(const C&a){B z;acb_abs(z.x,a.x,bits);return z;}
B bound(const C&a){return bound(mag(a));}
B floorMag(const C&a){mag_t t;mag_init(t);acb_get_mag_lower(t,a.x);B z;arf_set_mag(arb_midref(z.x),t);mag_clear(t);return z;}
C inflate(const C&a,const B&r){return C(inflate(a.real(),r),inflate(a.imag(),r));}
using Vec=array<C,2>;
C wedge(const Vec&x,const Vec&y){return x[0]*y[1]-x[1]*y[0];}
struct Kerr {
 B a,d,r,t,h,o,u,f;
 explicit Kerr(B z):a(2*z/(1+sqr(z))),d(1-2/(1+sqr(z))),r(2/(1+sqr(z))),t(2-r),h((sqr(z)-1)/4),o(1/(2*z)),u(z/2),f(1/(8*sqr(PI())*r*sqr(h))){}
};
