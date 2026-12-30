#pragma once
#include <flint/arb.h>
#include <flint/flint.h>
#include <iostream>
#include <array>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
inline slong prec;
inline void check(bool b,const string &what){if(!b)throw runtime_error(what);}
struct R {
 arb_t v;
 R(long n=0){arb_init(v);arb_set_si(v,n);}
 explicit R(string s){arb_init(v);check(!arb_set_str(v,s.c_str(),prec),"decimal");}
 R(const R&b){arb_init(v);arb_set(v,b.v);}
 R& operator=(const R&b){arb_set(v,b.v);return *this;}
 ~R(){arb_clear(v);}
 string str(int n=18)const{char*s=arb_get_str(v,n,0);string r(s);flint_free(s);return r;}
 bool pos()const{return arb_is_positive(v);}
 bool neg()const{return arb_is_negative(v);}
 bool zero()const{return arb_is_zero(v);}
};
#define BIN(sym,fun) inline R operator sym(const R&a,const R&b){R c;arb_##fun(c.v,a.v,b.v,prec);return c;}
BIN(+,add) BIN(-,sub) BIN(*,mul) BIN(/,div)
#undef BIN
#define UN(fun) inline R fun(const R&a){R c;arb_##fun(c.v,a.v,prec);return c;}
UN(sqrt) UN(atan) UN(exp) UN(log) UN(sin) UN(cos)
#undef UN
inline R operator-(const R&a){R c;arb_neg(c.v,a.v);return c;}
inline R ab(const R&a){R c;arb_abs(c.v,a.v);return c;}
inline R mid(const R&a){R c;arb_get_mid_arb(c.v,a.v);return c;}
inline R sq(const R&a){R c;arb_sqr(c.v,a.v,prec);return c;}
inline R pi(){R a;arb_const_pi(a.v,prec);return a;}
inline R pow2(int k){R a(1);arb_mul_2exp_si(a.v,a.v,k);return a;}
inline R hull(const R&a,const R&b){R c;arb_union(c.v,a.v,b.v,prec);return c;}
inline R pad(R a,const R&err){arb_add_error(a.v,err.v);return a;}
inline bool operator<(const R&a,const R&b){return arb_lt(a.v,b.v);}
inline bool operator>(const R&a,const R&b){return b<a;}
inline R rat(long n,long d){return R(n)/d;}
inline ostream& operator<<(ostream& o,const R&a){return o<<a.str();}
template<class F> R bisect(R l,R h,int bits,F test){
  check(test(l)==0 && test(h)==1,"initial signs");
  for(int i=0;i<bits;i++){R m=mid((l+h)/2);int k=test(m);
   check(k==0||k==1,"undecided sign "+m.str(46));
   (k? h:l)=m;
  }
  check(test(l)==0&&test(h)==1&&h-l<pow2(2-bits),"final signs");return hull(l,h);
}
