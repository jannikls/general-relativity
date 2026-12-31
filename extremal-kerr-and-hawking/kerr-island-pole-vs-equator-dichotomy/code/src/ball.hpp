#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/flint.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <thread>
#include <atomic>
#include <map>
#include <array>
#include <string>
using namespace std;
int prec;
void check(bool ok,const char* why){if(!ok){cerr<<"FAIL "<<why<<endl;abort();}}
struct R{
 arb_t z;
 R(double a=0){arb_init(z);arb_set_d(z,a);}
 explicit R(const string &x){arb_init(z);check(!arb_set_str(z,x.c_str(),prec),"parse");}
 R(const R&b){arb_init(z);arb_set(z,b.z);}
 R&operator=(const R&b){arb_set(z,b.z);return *this;}
 ~R(){arb_clear(z);}
 double d()const{return arf_get_d(arb_midref(z),ARF_RND_NEAR);}
 string str(int n=22)const{char*p=arb_get_str(z,n,0);string s(p);flint_free(p);return s;}
 R mid()const{R v;arb_get_mid_arb(v.z,z);return v;}
 R& widen(const R&u){arb_add_error(z,u.z);return *this;}
};
#define BIN(op,fun) inline R operator op (const R&a,const R&b){R c;fun(c.z,a.z,b.z,prec);return c;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#undef BIN
R operator-(const R&a){R b;arb_neg(b.z,a.z);return b;}
bool operator<(const R&a,const R&b){return arb_lt(a.z,b.z);}
R root(const R&a){R b;arb_sqrt(b.z,a.z,prec);return b;}
R ln(const R&a){R b;arb_log(b.z,a.z,prec);return b;}
R expR(const R&a){R b;arb_exp(b.z,a.z,prec);return b;}
R piR(){R b;arb_const_pi(b.z,prec);return b;}
R magR(const R&a){R b;arb_abs(b.z,a.z);return b;}
R pw(const R&a,int n){R b;arb_pow_ui(b.z,a.z,abs(n),prec);return n<0?R(1)/b:b;}
struct Z{
 acb_t z;
 Z(double x=0){acb_init(z);acb_set_d(z,x);}
 explicit Z(const R&r){acb_init(z);acb_set_arb(z,r.z);}
 Z(const Z&b){acb_init(z);acb_set(z,b.z);}
 Z&operator=(const Z&b){acb_set(z,b.z);return *this;}
 ~Z(){acb_clear(z);}
 Z& widen(const R&u){arb_add_error(acb_realref(z),u.z);arb_add_error(acb_imagref(z),u.z);return *this;}
};
#define BIN(op,fun) inline Z operator op (const Z&a,const Z&b){Z c;fun(c.z,a.z,b.z,prec);return c;}
BIN(+,acb_add) BIN(-,acb_sub) BIN(*,acb_mul) BIN(/,acb_div)
#undef BIN
Z operator-(const Z&a){Z b;acb_neg(b.z,a.z);return b;}
R magZ(const Z&a){R b;acb_abs(b.z,a.z,prec);return b;}
Z conjZ(const Z&a){Z b;acb_conj(b.z,a.z);return b;}
Z imagZ(){Z b;acb_onei(b.z);return b;}
