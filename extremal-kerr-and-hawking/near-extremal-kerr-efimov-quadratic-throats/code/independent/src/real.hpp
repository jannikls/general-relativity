#pragma once
#include <flint/arb_mat.h>
#include <flint/acb.h>
#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <string>
#include <map>
#include <stdexcept>
using namespace std;
long prec;
void check(bool b,string msg){if(!b)throw runtime_error(msg);}
struct R{
 arb_t a;
 R(long n=0){arb_init(a);arb_set_si(a,n);}
 explicit R(string s):R(){check(arb_set_str(a,s.c_str(),prec)==0,s);}
 R(const R& z):R(){arb_set(a,z.a);}
 R(R&& z) noexcept:R(){arb_swap(a,z.a);}
 R& operator=(R z){arb_swap(a,z.a);return *this;}
 ~R(){arb_clear(a);}
 int sign()const{return arb_is_negative(a)?-1:arb_is_positive(a)?1:0;}
 string str(int k=18)const{char*s=arb_get_str(a,k,0);string z(s);flint_free(s);return z;}
};
#define BIN(s,name) R operator s(const R& x,const R& y){R r;arb_##name(r.a,x.a,y.a,prec);return r;}
BIN(+,add) BIN(-,sub) BIN(*,mul) BIN(/,div)
#undef BIN
#define UN(name) R name(const R& x){R r;arb_##name(r.a,x.a,prec);return r;}
UN(sqrt) UN(sin) UN(cos) UN(exp) UN(log)
#undef UN
bool operator<(const R& x,const R& y){return arb_lt(x.a,y.a);}
bool operator>(const R& x,const R& y){return y<x;}
R sq(const R& x){R r;arb_sqr(r.a,x.a,prec);return r;}
R center(const R& x){R r;arb_get_mid_arb(r.a,x.a);return r;}
R radius(const R& x){R r;arb_get_rad_arb(r.a,x.a);return r;}
R sup(const R& x){R r;arb_get_abs_ubound_arf(arb_midref(r.a),x.a,prec);return r;}
R grow(R x,const R& pad){arb_add_error(x.a,pad.a);return x;}
R span(const R& x,const R& y){R r;arb_union(r.a,x.a,y.a,prec);return r;}
R pi(){R r;arb_const_pi(r.a,prec);return r;}
R frac(long n,long d){return R(n)/d;}
R bigger(R x,R y){return sup(x)>sup(y)?sup(x):sup(y);}
using V=vector<R>;
R norm(const V& a){R b;for(auto& x:a)b=b+sup(x);return sup(b);}
struct Matrix{
 arb_mat_t mat;
 Matrix(int n,int m){arb_mat_init(mat,n,m);}
 Matrix(const Matrix&)=delete;
 ~Matrix(){arb_mat_clear(mat);}
 arb_ptr cell(int i,int j){return arb_mat_entry(mat,i,j);}
 void put(int i,int j,const R& x){arb_set(cell(i,j),x.a);}
 void inc(int i,int j,const R& x){arb_add(cell(i,j),cell(i,j),x.a,prec);}
 R get(int i,int j){R x;arb_set(x.a,cell(i,j));return x;}
};
