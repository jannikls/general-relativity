#pragma once
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb.h>
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
static slong bits;
void check(bool b, string s) { if(!b) throw runtime_error(s); }
struct B {
    arb_t v;
    B(long a=0){arb_init(v);arb_set_si(v,a);}
    B(const B& a){arb_init(v);arb_set(v,a.v);}
    B& operator=(const B& a){arb_set(v,a.v);return *this;}
    ~B(){arb_clear(v);}
    string str(int n=35)const{check(arb_is_finite(v),"nonfinite"); char* p=arb_get_str(v,n,0); string s(p);flint_free(p);return s;}
};
B num(string s){B a;check(!arb_set_str(a.v,s.c_str(),bits),"decimal");return a;}
B pi(){B a;arb_const_pi(a.v,bits);return a;}
B mid(const B&a){B m;arb_get_mid_arb(m.v,a.v);return m;}
B hull(const B&a,const B&b){B m;arb_union(m.v,a.v,b.v,bits);return m;}
B abs(const B&a){B m;arb_abs(m.v,a.v);return m;}
bool operator<(const B&a,const B&b){return arb_lt(a.v,b.v);}
#define FUNC(f) B f(const B&a){B m;arb_##f(m.v,a.v,bits);return m;}
FUNC(sqrt) FUNC(exp) FUNC(log) FUNC(log1p) FUNC(atan) FUNC(sinh) FUNC(atanh) FUNC(expm1)
#define OP(op,f) B operator op(const B&a,const B&b){B m;arb_##f(m.v,a.v,b.v,bits);return m;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
B sq(B a){return a*a;}
void setup(const char* val){flint_set_num_threads(1);bits=stoi(val);check(bits==256||bits==512,"precision");}
void emit(string key, B a){cout<<key<<" "<<a.str(52)<<"\n";}
