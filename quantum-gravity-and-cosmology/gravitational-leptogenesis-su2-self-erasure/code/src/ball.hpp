#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_hypgeom.h>
#include <cassert>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>
#include <cmath>
#include <vector>
#include <array>
#include <thread>
#include <algorithm>
#include <stdexcept>
using namespace std;
inline thread_local slong prec=256;
struct B {
 arb_t v;
 B(){arb_init(v);}
 B(int a):B(){arb_set_si(v,a);}
 explicit B(const char *s):B(){if(arb_set_str(v,s,prec)) throw runtime_error(s);}
 B(const B& a):B(){arb_set(v,a.v);}
 B(B&&a) noexcept:B(){arb_swap(v,a.v);}
 B& operator=(const B& a){arb_set(v,a.v);return *this;}
 ~B(){arb_clear(v);}
 string str(int n=18)const{char*s=arb_get_str(v,n,0);string t(s);flint_free(s);return t;}
 double mid()const{return arf_get_d(arb_midref(v),ARF_RND_NEAR);}
 B point()const{B b;arb_get_mid_arb(b.v,v);return b;}
 B upper()const{B b;arb_get_ubound_arf(arb_midref(b.v),v,prec);return b;}
 B lower()const{B b;arb_get_lbound_arf(arb_midref(b.v),v,prec);return b;}
 bool zero()const{return arb_contains_zero(v);}
 bool has(const B&x)const{return arb_contains(v,x.v);}
 bool ok()const{return arb_is_finite(v);}
};
#define BIN(OP,F) inline B operator OP(const B&a,const B&b){B z;F(z.v,a.v,b.v,prec);return z;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#define UNA(N,F) inline B N(const B&a){B z;F(z.v,a.v,prec);return z;}
UNA(sin,arb_sin) UNA(cos,arb_cos) UNA(sqrt,arb_sqrt) UNA(log,arb_log) UNA(exp,arb_exp)
inline B operator-(const B&a){B z;arb_neg(z.v,a.v);return z;}
inline B abs(const B&a){B z;arb_abs(z.v,a.v);return z;}
inline B sq(const B&a){return a*a;}
inline B cube(const B&a){return a*sq(a);}
inline B pi(){B z;arb_const_pi(z.v,prec);return z;}
inline bool operator<(const B&a,const B&b){return arb_lt(a.v,b.v);}
inline B hull(const B&a,const B&b){B z;arb_union(z.v,a.v,b.v,prec);return z;}
inline B mx(const B&a,const B&b){B z;arb_max(z.v,a.v,b.v,prec);return z;}
inline ostream& operator<<(ostream&o,const B&x){return o<<x.str();}
inline void require(bool test,string s){if(!test)throw runtime_error(s);}
