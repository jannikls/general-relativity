#include <concepts>
#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <array>
#include <stdexcept>
using namespace std;
slong bits;
void must(bool ok,const string& name){if(!ok) throw runtime_error(name);}
struct Ball{
 arb_t x;
 Ball(long n=0){arb_init(x);arb_set_si(x,n);}
 template<std::floating_point T> Ball(T)=delete;
 Ball(const Ball& a){arb_init(x);arb_set(x,a.x);}
 Ball& operator=(const Ball& a){arb_set(x,a.x);return *this;}
 ~Ball(){arb_clear(x);}
};
Ball dec(string s){Ball a;must(!arb_set_str(a.x,s.c_str(),bits),"decimal");return a;}
Ball pi(){Ball a;arb_const_pi(a.x,bits);return a;}
Ball operator-(Ball a){arb_neg(a.x,a.x);return a;}
#define BINARY(op,fn) Ball operator op(Ball a,const Ball& b){fn(a.x,a.x,b.x,bits);return a;}
BINARY(+,arb_add) BINARY(-,arb_sub) BINARY(*,arb_mul) BINARY(/,arb_div)
#define UNARY(op,fn) Ball op(Ball a){fn(a.x,a.x,bits);return a;}
UNARY(sqrt,arb_sqrt) UNARY(log,arb_log) UNARY(exp,arb_exp) UNARY(sinh,arb_sinh) UNARY(cosh,arb_cosh)
Ball abs(Ball a){arb_abs(a.x,a.x);return a;}
Ball pow(Ball a,int n){must(n>=0,"power");arb_pow_ui(a.x,a.x,n,bits);return a;}
Ball root(Ball a,int n){arb_root_ui(a.x,a.x,n,bits);return a;}
Ball sq(const Ball& a){return a*a;}
bool operator<(const Ball& a,const Ball& b){return arb_lt(a.x,b.x);}
bool meets(const Ball& a,const Ball& b){return arb_overlaps(a.x,b.x);}
Ball mid(Ball a){arb_get_mid_arb(a.x,a.x);return a;}
Ball rad(Ball a){arb_get_rad_arb(a.x,a.x);return a;}
Ball up(const Ball& a){Ball b;arb_get_ubound_arf(arb_midref(b.x),a.x,bits);return b;}
Ball lo(const Ball& a){return -up(-a);}
Ball hull(Ball a,const Ball& b){arb_union(a.x,a.x,b.x,bits);return a;}
Ball widen(Ball a,const Ball& b){arb_add_error(a.x,b.x);return a;}
string box(const Ball& a,int n=18){
 must(arb_is_finite(a.x),"nonfinite");
 Ball t=a*pow(Ball(10),n);
 auto integer=[](const Ball& v,arf_rnd_t rnd){
  fmpz_t z; fmpz_init(z);arf_get_fmpz(z,arb_midref(v.x),rnd);
  char* s=fmpz_get_str(nullptr,10,z);string r(s);flint_free(s);fmpz_clear(z);return r;
 };
 return "["+integer(lo(t),ARF_RND_FLOOR)+","+integer(up(t),ARF_RND_CEIL)+"]e-"+to_string(n);
}
struct Z{
 acb_t x;
 Z(){acb_init(x);}
 Z(const Ball& a,const Ball& b=0){acb_init(x);acb_set_arb_arb(x,a.x,b.x);}
 Z(const Z& a){acb_init(x);acb_set(x,a.x);}
 Z& operator=(const Z& a){acb_set(x,a.x);return *this;}
 ~Z(){acb_clear(x);}
};
#define ZBIN(op,fn) Z operator op(Z a,const Z& b){fn(a.x,a.x,b.x,bits);return a;}
ZBIN(+,acb_add) ZBIN(-,acb_sub) ZBIN(*,acb_mul) ZBIN(/,acb_div)
Z operator*(Z a,const Ball& b){acb_mul_arb(a.x,a.x,b.x,bits);return a;}
void add(Z& a,const Z& b,const Ball& r){acb_addmul_arb(a.x,b.x,r.x,bits);}
Z bar(Z a){acb_conj(a.x,a.x);return a;}
Z cis(Ball a){Z z;arb_sin_cos(acb_imagref(z.x),acb_realref(z.x),a.x,bits);return z;}
Ball norm1(const Z& a){Ball r;acb_abs(r.x,a.x,bits);return r;}
Z widen(Z a,Ball b){acb_add_error_arb(a.x,b.x);return a;}
Ball recenter(Z& a){
 Ball r,t;arb_get_rad_arb(r.x,acb_realref(a.x));arb_get_rad_arb(t.x,acb_imagref(a.x));
 acb_get_mid(a.x,a.x);return r+t;
}
