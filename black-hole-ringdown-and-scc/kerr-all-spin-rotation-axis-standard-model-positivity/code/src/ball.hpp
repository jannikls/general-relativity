#pragma once
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <thread>
#include <atomic>
#include <string>
inline slong prec=256;
inline void check(bool b,const char* why){if(!b){fprintf(stderr,"FAILED %s\n",why);abort();}}
inline int integer_arg(const char *s){
 char *end=nullptr;
 errno=0;
 long x=std::strtol(s,&end,10);
 check(errno==0 && end!=s && *end==0 && x>=0 && x<=INT_MAX,"integer argument");
 return static_cast<int>(x);
}
inline void precision_arg(int argc,char **argv){
 check(argc>=2,"missing precision");
 prec=integer_arg(argv[1]);
 check(prec==256||prec==512,"precision");
}
inline int worker_args(int argc,char **argv){
 precision_arg(argc,argv);
 check(argc>=3,"missing workers");
 int workers=integer_arg(argv[2]);
 check(workers>=1 && workers<=2,"workers");
 return workers;
}
struct A{
 arb_t a;
 A(){arb_init(a);} A(int v){arb_init(a);arb_set_si(a,v);}
 A(const A&o){arb_init(a);arb_set(a,o.a);}
 A&operator=(const A&o){arb_set(a,o.a);return *this;}
 ~A(){arb_clear(a);}
 void print(int n=18)const{arb_printn(a,n,0);}
};
struct Z{
 acb_t a;
 Z(){acb_init(a);} Z(int v){acb_init(a);acb_set_si(a,v);}
 Z(const A&r,const A&i=0){acb_init(a);acb_set_arb_arb(a,r.a,i.a);}
 Z(const Z&o){acb_init(a);acb_set(a,o.a);}
 Z&operator=(const Z&o){acb_set(a,o.a);return *this;}
 ~Z(){acb_clear(a);}
 A re()const{A r;acb_get_real(r.a,a);return r;}
 A im()const{A r;acb_get_imag(r.a,a);return r;}
 void print()const{acb_printn(a,16,0);}
};
#define BIN(T,op,f) inline T operator op(const T&x,const T&y){T r;f(r.a,x.a,y.a,prec);return r;} \
 inline T operator op(int x,const T&y){return T(x) op y;} inline T operator op(const T&x,int y){return x op T(y);}
BIN(A,+,arb_add) BIN(A,-,arb_sub) BIN(A,*,arb_mul) BIN(A,/,arb_div)
BIN(Z,+,acb_add) BIN(Z,-,acb_sub) BIN(Z,*,acb_mul) BIN(Z,/,acb_div)
#define UN(T,n,f) inline T n(const T&x){T r; f(r.a,x.a,prec);return r;}
UN(A,sqrt,arb_sqrt) UN(A,exp,arb_exp) UN(A,log,arb_log) UN(A,sinh,arb_sinh) UN(A,cosh,arb_cosh) UN(Z,exp,acb_exp)
inline A operator-(const A&x){A r;arb_neg(r.a,x.a);return r;}
inline Z operator-(const Z&x){Z r;acb_neg(r.a,x.a);return r;}
inline Z conj(const Z&x){Z r;acb_conj(r.a,x.a);return r;}
inline A ab(const Z&x){A r;acb_abs(r.a,x.a,prec);return r;}
inline A ab(const A&x){A r;arb_abs(r.a,x.a);return r;}
inline A pow(const A&x,int k){A r;arb_pow_ui(r.a,x.a,std::abs(k),prec);return k<0?1/r:r;}
inline A sq(const A&x){A r;arb_sqr(r.a,x.a,prec);return r;}
inline A pi(){A r;arb_const_pi(r.a,prec);return r;}
inline A hull(const A&x,const A&y){A r;arb_union(r.a,x.a,y.a,prec);return r;}
inline A up(const A&x){A r;arb_get_ubound_arf(arb_midref(r.a),x.a,prec);return r;}
inline A hi(const A&x,const A&y){A r;arb_max(r.a,x.a,y.a,prec);return up(r);}
inline bool operator<(const A&x,const A&y){return arb_lt(x.a,y.a);}
inline A err(A x,const A&e){arb_add_error(x.a,e.a);return x;}
inline Z err(Z x,const A&e){acb_add_error_arb(x.a,e.a);return x;}
inline const Z I(0,1);
inline Z operator*(const A&x,const Z&y){Z r;acb_mul_arb(r.a,y.a,x.a,prec);return r;}
inline Z operator*(const Z&y,const A&x){Z r;acb_mul_arb(r.a,y.a,x.a,prec);return r;}
