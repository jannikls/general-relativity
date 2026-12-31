#pragma once
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
using namespace std;
static slong prec;
inline void check(bool ok,const string& name){if(!ok)throw runtime_error(name);}
struct B{
    arb_t t;
    B(){arb_init(t);}
    B(int x):B(){arb_set_si(t,x);}
    explicit B(const string& s):B(){check(!arb_set_str(t,s.c_str(),prec),"parse "+s);}
    B(const B& a):B(){arb_set(t,a.t);}
    B(B&& a) noexcept:B(){arb_swap(t,a.t);}
    B& operator=(B a){arb_swap(t,a.t);return *this;}
    ~B(){arb_clear(t);}
};
B readB(istream& f){string s;check(bool(f>>s),"EOF");return B(s);}
ostream& operator<<(ostream& o,const B& a){
    char *x=arb_get_str(a.t,17,0);o<<x;flint_free(x);return o;
}
#define BIN(OP,F) B operator OP(const B& x,const B& y){B a;F(a.t,x.t,y.t,prec);return a;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#define UN(NAME,F) B NAME(const B& x){B a;F(a.t,x.t,prec);return a;}
UN(sqroot,arb_sqrt) UN(ex,arb_exp) UN(lnb,arb_log) UN(asinhb,arb_asinh) UN(atnb,arb_atan)
UN(cb,arb_cos) UN(sb,arb_sin) UN(erfcb,arb_hypgeom_erfc)
B operator-(const B& x){B a;arb_neg(a.t,x.t);return a;}
B powb(const B& x,int n){B a;arb_pow_ui(a.t,x.t,n,prec);return a;}
B sq(const B& x){return x*x;}
B root(const B& x,int n){B a;arb_root_ui(a.t,x.t,n,prec);return a;}
B pi(){B a;arb_const_pi(a.t,prec);return a;}
B widen(B x,const B& err){arb_add_error(x.t,err.t);return x;}
bool operator<(const B& x,const B& y){return arb_lt(x.t,y.t);}
B hull(const B& x,const B& y){B a;arb_union(a.t,x.t,y.t,prec);return a;}
void between(const B& a,const string& l,const string& u){check(B(l)<a && a<B(u),"bracket "+l+" "+u);}
