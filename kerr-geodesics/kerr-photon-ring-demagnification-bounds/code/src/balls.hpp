#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_elliptic.h>
#include <flint/acb_calc.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <thread>
#include <vector>
using namespace std;
static slong prec;
static void check(bool cond,const string& msg){ if(!cond){cerr<<"REJECT "<<msg<<endl; std::_Exit(2);} }
struct B{
    arb_t a;
    B(long n=0){arb_init(a);arb_set_si(a,n);}
    explicit B(string s){arb_init(a);check(!arb_set_str(a,s.c_str(),prec),"parse "+s);}
    B(const B& o){arb_init(a);arb_set(a,o.a);}
    B& operator=(const B& o){arb_set(a,o.a);return *this;}
    ~B(){arb_clear(a);}
    string str()const{char*s=arb_get_str(a,prec==256?57:128,0); string t(s);flint_free(s);return t;}
    double mid()const{return arf_get_d(arb_midref(a),ARF_RND_NEAR);}
};
#define BIN(OP,FN) inline B operator OP(const B&x,const B&y){B z; FN(z.a,x.a,y.a,prec);return z;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#define UN(OP,FN) inline B OP(const B&x){B z; FN(z.a,x.a,prec);return z;}
UN(root,arb_sqrt) UN(expo,arb_exp) UN(sine,arb_sin) UN(cosine,arb_cos)
inline B operator-(const B&x){B y;arb_neg(y.a,x.a);return y;}
inline B operator^(const B&x,unsigned n){B y;arb_pow_ui(y.a,x.a,n,prec);return y;}
inline B sq(const B&x){return x*x;}
inline B pi(){B x;arb_const_pi(x.a,prec);return x;}
inline B hull(const B&x,const B&y){B t;arb_union(t.a,x.a,y.a,prec);return t;}
inline bool pos(const B&x){return arb_is_positive(x.a);}
inline bool neg(const B&x){return arb_is_negative(x.a);}
inline B magB(const B&x){B y;arb_abs(y.a,x.a);return y;}
inline B upper(const B&x){B y; arb_get_ubound_arf(arb_midref(y.a),x.a,prec);return y;}
inline B lower(const B&x){return -upper(-x);}
inline B big(const B&x,const B&y){B z; arb_max(z.a,x.a,y.a,prec);return z;}
inline B pow2(long n){B y(1);arb_mul_2exp_si(y.a,y.a,n);return y;}
inline B ell(char f,const B&m,const B&n=0){
    acb_t y,z,t; acb_init(y);acb_init(z);acb_init(t);acb_set_arb(y,m.a);acb_set_arb(t,n.a);
    if(f=='K')acb_elliptic_k(z,y,prec);
    else if(f=='E')acb_elliptic_e(z,y,prec);
    else acb_elliptic_pi(z,t,y,prec);
    B b;arb_set(b.a,acb_realref(z));check(acb_is_finite(z)&&arb_contains_zero(acb_imagref(z)),"elliptic");
    acb_clear(t);acb_clear(y);acb_clear(z);return b;
}
static map<string,string> rows;
static mutex lockrows;
void out(string key,const B&x,int bits=120){
    check(arb_is_finite(x.a)&&(arb_is_zero(x.a)||arb_rel_accuracy_bits(x.a)>=bits),"precision "+key+" "+x.str());
    lock_guard<mutex>l(lockrows);check(rows.emplace(key,x.str()).second,"duplicate "+key);
}
template<class F> B solve(B lo,B hi,F fun,int loss=40){
    check(neg(fun(lo))&&pos(fun(hi)),"root sides");
    for(int i=0;i<prec-loss;i++){
        B mid=(lo+hi)/2,y=fun(mid);
        if(neg(y))lo=mid;else if(pos(y))hi=mid;else break;
    }
    check(neg(fun(lo))&&pos(fun(hi)),"lost bracket");
    return hull(lo,hi);
}
