#pragma once
#include <flint/arb.h>
#include <flint/flint.h>
#include <iostream>
#include <stdexcept>
#include <array>
#include <thread>
#include <string>
#include <algorithm>
#include <cmath>
using namespace std;
static slong prec;
struct B {
    arb_t a;
    B(long x=0){arb_init(a); arb_set_si(a,x);}
    B(const B& x){arb_init(a); arb_set(a,x.a);}
    B& operator=(const B& x){arb_set(a,x.a);return *this;}
    ~B(){arb_clear(a);}
    bool pos()const{return arb_is_positive(a);}
    bool neg()const{return arb_is_negative(a);}
    bool zeroIn()const{return arb_contains_zero(a);}
    bool good()const{return arb_is_finite(a);}
    string str()const{char*s=arb_get_str(a,14,0);string z(s);flint_free(s);return z;}
};
inline B operator+(const B& x,const B& y){B z;arb_add(z.a,x.a,y.a,prec);return z;}
inline B operator-(const B& x,const B& y){B z;arb_sub(z.a,x.a,y.a,prec);return z;}
inline B operator-(const B& x){B z;arb_neg(z.a,x.a);return z;}
inline B operator*(const B& x,const B& y){B z;arb_mul(z.a,x.a,y.a,prec);return z;}
inline B operator/(const B& x,const B& y){B z;arb_div(z.a,x.a,y.a,prec);return z;}
inline B root(const B& x){B z;arb_sqrt(z.a,x.a,prec);return z;}
inline B box(const B& l,const B& r){B z;arb_union(z.a,l.a,r.a,prec);return z;}
inline B dyad(long n,int p){B z(n);arb_mul_2exp_si(z.a,z.a,-p);return z;}
inline void require(bool b,const char* why){if(!b)throw runtime_error(why);}
