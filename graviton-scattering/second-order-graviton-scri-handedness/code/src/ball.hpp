#pragma once
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <vector>
#include <string>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <array>
#include <cmath>
using namespace std;
static slong prec=256;
void check(bool yes,string what){if(!yes) throw runtime_error(what);}
struct C {
 acb_t z;
 C(long x=0){acb_init(z); acb_set_si(z,x);}
 C(const C& b){acb_init(z); acb_set(z,b.z);}
 C(C&& b) noexcept {acb_init(z); acb_swap(z,b.z);}
 ~C(){acb_clear(z);}
 C& operator=(C b){acb_swap(z,b.z);return *this;}
 C& operator+=(const C& b){acb_add(z,z,b.z,prec);return *this;}
 C& operator-=(const C& b){acb_sub(z,z,b.z,prec);return *this;}
 C& operator*=(const C& b){acb_mul(z,z,b.z,prec);return *this;}
 C operator-()const{C r;acb_neg(r.z,z);return r;}
 double val()const{return arf_get_d(arb_midref(acb_realref(z)),ARF_RND_NEAR);}
 double rad()const{return max(mag_get_d(arb_radref(acb_realref(z))),mag_get_d(arb_radref(acb_imagref(z))));}
 string str(int n=22)const{char *s=arb_get_str(acb_realref(z),n,ARB_STR_NO_RADIUS);string out(s);flint_free(s);return out;}
 string ball(int n=26)const{char *s=arb_get_str(acb_realref(z),n,0);string out(s);flint_free(s);return out;}
 bool zero()const{return acb_is_zero(z);}
 bool includes0()const{return acb_contains_zero(z);}
 void inflate(const C& bound){acb_add_error_arb(z,acb_realref(bound.z));}
};
#define BINARY(op,fn) C operator op(const C& a,const C& b){C c;fn(c.z,a.z,b.z,prec);return c;}
BINARY(+,acb_add) BINARY(-,acb_sub) BINARY(*,acb_mul) BINARY(/,acb_div)
C operator*(const C& a,long b){C c;acb_mul_si(c.z,a.z,b,prec);return c;}
C operator*(long b,const C& a){return a*b;}
C operator/(const C& a,long b){C c;acb_div_si(c.z,a.z,b,prec);return c;}
bool operator<(const C& a,const C& b){return arb_lt(acb_realref(a.z),acb_realref(b.z));}
C conjg(const C& a){C r;acb_conj(r.z,a.z);return r;}
C re(const C& a){C r;arb_set(acb_realref(r.z),acb_realref(a.z));return r;}
C im(const C& a){C r;arb_set(acb_realref(r.z),acb_imagref(a.z));return r;}
C magC(const C& a){C r;acb_abs(acb_realref(r.z),a.z,prec);return r;}
C norm2(const C& a){C r=magC(a);return r*r;}
C expC(const C& a){C r;acb_exp(r.z,a.z,prec);return r;}
C logC(const C& a){C r;acb_log(r.z,a.z,prec);return r;}
C powC(const C& a,int n){C r;acb_pow_ui(r.z,a.z,n,prec);return r;}
C realD(double a){C r;acb_set_d(r.z,a);return r;}
C rat(long a,long b){return C(a)/b;}
C I(){C r;acb_onei(r.z);return r;}
C star(const C& r){return r+2*logC((r-2)/2);}
C lapse(const C& r){return (r-2)/r;}
C up(const C& x){C r;arb_get_ubound_arf(arb_midref(acb_realref(r.z)),acb_realref(x.z),prec);return r;}
using Poly=vector<C>;
C at(const Poly& a,int j){return j<0 || j>=int(a.size()) ? C(0):a[j];}
Poly operator*(const Poly& a,const Poly& b){Poly c(a.size()+b.size()-1); for(size_t j=0;j<a.size();j++)for(size_t k=0;k<b.size();k++)c[j+k]+=a[j]*b[k];return c;}
Poly operator+(Poly a,const Poly& b){a.resize(max(a.size(),b.size()));for(size_t j=0;j<b.size();++j)a[j]+=b[j];return a;}
Poly operator-(Poly a,const Poly& b){a.resize(max(a.size(),b.size()));for(size_t j=0;j<b.size();++j)a[j]-=b[j];return a;}
Poly operator*(const C& x,Poly a){for(auto& u:a)u*=x;return a;}
struct Y {C v,d;}; // value, ordinary r derivative unless specified
Y horner(const Poly& a,const C& x){
 C y=a.back(),dy;
 for(int k=int(a.size())-2;k>=0;k--){dy=dy*x+y;y=y*x+a[k];}return {y,dy};
}
C sumabs(const Poly& a,const C& x){C y;for(int k=int(a.size())-1;k>=0;k--)y=y*x+magC(a[k]);return y;}
