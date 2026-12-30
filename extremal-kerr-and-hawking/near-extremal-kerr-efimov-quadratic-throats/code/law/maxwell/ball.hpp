#pragma once
#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <algorithm>
#include <array>
#include <map>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
using namespace std;
inline long bits;
inline void need(bool v,string why){if(!v)throw runtime_error(why);}
struct B{
 arb_t x;
 B(long n=0){arb_init(x);arb_set_si(x,n);}
 explicit B(string s){arb_init(x);need(!arb_set_str(x,s.c_str(),bits),"decimal");}
 B(const B&a){arb_init(x);arb_set(x,a.x);}
 B(B&&a) noexcept{arb_init(x);arb_swap(x,a.x);}
 B&operator=(B a){arb_swap(x,a.x);return *this;}
 ~B(){arb_clear(x);}
 string out(int n=45)const{auto p=arb_get_str(x,n,0);string s(p);flint_free(p);return s;}
 int sign()const{return arb_is_positive(x)?1:arb_is_negative(x)?-1:0;}
};
#define OP(s,f) inline B operator s(const B&a,const B&b){B z;arb_##f(z.x,a.x,b.x,bits);return z;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
#undef OP
#define UF(f) inline B f(const B&a){B z;arb_##f(z.x,a.x,bits);return z;}
UF(exp) UF(log) UF(sqrt) UF(atan) UF(cos) UF(sin)
#undef UF
inline B operator-(const B&a){B z;arb_neg(z.x,a.x);return z;}
inline B magb(const B&a){B z;arb_abs(z.x,a.x);return z;}
inline B mid(const B&a){B z;arb_get_mid_arb(z.x,a.x);return z;}
inline B rad(const B&a){B z;arb_get_rad_arb(z.x,a.x);return z;}
inline B wide(B a,const B&b){arb_add_error(a.x,b.x);return a;}
inline B hull(const B&a,const B&b){B z;arb_union(z.x,a.x,b.x,bits);return z;}
inline B pi(){B z;arb_const_pi(z.x,bits);return z;}
inline B pow2(long n){B z=1;arb_mul_2exp_si(z.x,z.x,n);return z;}
inline B sq(B a){B z;arb_sqr(z.x,a.x,bits);return z;}
inline bool operator<(const B&a,const B&b){return arb_lt(a.x,b.x);}
inline bool operator>(const B&a,const B&b){return b<a;}
inline B rat(long n,long d){return B(n)/d;}
struct C{
 B re,im;
 C(B a,B b=0):re(a),im(b){}
 C(long n=0):re(n){}
 friend C operator+(C a,C b){return {a.re+b.re,a.im+b.im};}
 friend C operator-(C a,C b){return {a.re-b.re,a.im-b.im};}
 friend C operator*(C a,C b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};}
 friend C operator/(C a,C b){B q=sq(b.re)+sq(b.im);return a*C(b.re/q,-b.im/q);}
};
inline B arg(C a){B z;arb_atan2(z.x,a.im.x,a.re.x,bits);return z;}
inline B logarg(B x,B y){acb_t t;acb_init(t);acb_set_arb_arb(t,x.x,y.x);acb_lgamma(t,t,bits);B b;arb_set(b.x,acb_imagref(t));acb_clear(t);return b;}
inline B norm1(C a){return magb(a.re)+magb(a.im);}
