#pragma once
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <vector>
#include <string>
#include <stdexcept>
inline slong prec=256;
struct R{
 arb_t z;
 R(){arb_init(z);}
 R(int n):R(){arb_set_si(z,n);}
 explicit R(double d):R(){arb_set_d(z,d);}
 explicit R(const char* x):R(){if(arb_set_str(z,x,prec))throw std::runtime_error(x);}
 R(const R& b):R(){arb_set(z,b.z);}
 R(R&& b):R(){arb_swap(z,b.z);}
 ~R(){arb_clear(z);}
 R& operator=(R b){arb_swap(z,b.z);return *this;}
 double val()const{return arf_get_d(arb_midref(z),ARF_RND_NEAR);}
 std::string str(int n=16)const{char*s=arb_get_str(z,n,0);std::string t(s);flint_free(s);return t;}
};
#define OP(f,op) inline R operator op(const R&a,const R&b){R c;arb_##f(c.z,a.z,b.z,prec);return c;}
OP(add,+) OP(sub,-) OP(mul,*) OP(div,/)
#undef OP
inline bool operator<(const R&a,const R&b){return arb_lt(a.z,b.z);}
inline bool operator>(const R&a,const R&b){return b<a;}
inline R operator-(const R&a){R c;arb_neg(c.z,a.z);return c;}
#define FN(f) inline R f(const R&a){R c;arb_##f(c.z,a.z,prec);return c;}
FN(sqrt) FN(log) FN(exp) FN(sinh) FN(cosh) FN(sin) FN(cos) FN(acos)
#undef FN
inline R abs(const R&a){R c;arb_abs(c.z,a.z);return c;}
inline R pi(){R c;arb_const_pi(c.z,prec);return c;}
inline R box(const R&a,const R&b){R c;arb_union(c.z,a.z,b.z,prec);return c;}
inline R up(const R&a){R b;arb_get_ubound_arf(arb_midref(b.z),a.z,prec);return b;}
inline R lo(const R&a){R b;arb_get_lbound_arf(arb_midref(b.z),a.z,prec);return b;}
inline R maxR(const R&a,const R&b){R c;arb_max(c.z,a.z,b.z,prec);return c;}
inline R sq(const R&a){R c;arb_sqr(c.z,a.z,prec);return c;}
inline R power(const R&a,unsigned n){R c;arb_pow_ui(c.z,a.z,n,prec);return c;}
inline void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
struct C{
 acb_t z;
 C(){acb_init(z);}
 C(int n):C(){acb_set_si(z,n);}
 C(const R&a):C(){acb_set_arb(z,a.z);}
 C(const R&a,const R&b):C(){acb_set_arb_arb(z,a.z,b.z);}
 C(const C& b):C(){acb_set(z,b.z);}
 C(C&& b):C(){acb_swap(z,b.z);}
 ~C(){acb_clear(z);}
 C& operator=(C b){acb_swap(z,b.z);return *this;}
 R re()const{R a;acb_get_real(a.z,z);return a;}
 R im()const{R a;acb_get_imag(a.z,z);return a;}
};
#define OP(f,op) inline C operator op(const C&a,const C&b){C c;acb_##f(c.z,a.z,b.z,prec);return c;}
OP(add,+) OP(sub,-) OP(mul,*) OP(div,/)
#undef OP
inline C operator-(const C&a){C c;acb_neg(c.z,a.z);return c;}
inline C conj(const C&a){C c;acb_conj(c.z,a.z);return c;}
inline C exp(const C&a){C c;acb_exp(c.z,a.z,prec);return c;}
inline C sq(const C&a){C c;acb_sqr(c.z,a.z,prec);return c;}
inline R abs(const C&a){R c;acb_abs(c.z,a.z,prec);return c;}
inline R norm(const C&a){return sq(a.re())+sq(a.im());}
inline R upper(const C&a){return up(abs(a));}
