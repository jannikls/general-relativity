// Exact Laurent series in h over Q (FLINT fmpq). Drop-in replacement for scal.hpp: same interface, no modular arithmetic.
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <functional>
#include <array>
#include <ctime>
#include <flint/flint.h>
#include <flint/fmpq.h>
typedef uint64_t u64; typedef int64_t i64;
#define CHECK(c,...) do{ if(!(c)){ fprintf(stderr,"CHECK failed %s:%d: %s ",__FILE__,__LINE__,#c); fprintf(stderr,__VA_ARGS__); fprintf(stderr,"\n"); std::exit(3);} }while(0)
struct Z0{ u64 a; };
struct QQ{ fmpq_t q; QQ(){fmpq_init(q);} QQ(const QQ&o){fmpq_init(q);fmpq_set(q,o.q);} QQ(QQ&&o)noexcept{q[0]=o.q[0];fmpq_init(o.q);}
  QQ& operator=(const QQ&o){fmpq_set(q,o.q);return *this;} QQ& operator=(QQ&&o)noexcept{fmpq_swap(q,o.q);return *this;} ~QQ(){fmpq_clear(q);} bool z()const{return fmpq_is_zero(q);} };
static void setprime(u64){}
#ifndef KH
#define KH 9
#endif
static const int INF=100000;
struct S{ int v,n; std::vector<QQ> c; S():v(INF),n(0){} };
static inline void norm(S&r){int d=0;while(d<r.n&&r.c[d].z())d++; if(d){r.c.erase(r.c.begin(),r.c.begin()+d);r.n-=d;r.v+=d;}}
static inline S si(i64 n){S r;if(n==0)return r;r.v=0;r.n=KH;r.c.resize(KH);fmpq_set_si(r.c[0].q,n,1);return r;}
static inline S sh(){S r=si(1);r.v=1;return r;}
static inline S addsub(const S&a,const S&b,bool neg){
  if(b.v==INF)return a;
  if(a.v==INF){ if(!neg)return b; S r=b;for(int i=0;i<r.n;i++)fmpq_neg(r.c[i].q,r.c[i].q);return r;}
  S r;int hi=std::min(a.v+a.n,b.v+b.n);int lo=std::min(a.v,b.v); if(lo>hi)lo=hi;
  int n=hi-lo; if(n>KH)n=KH; r.v=lo;r.n=n;r.c.resize(n);
  for(int i=0;i<n;i++){int ia=lo+i-a.v,ib=lo+i-b.v;bool ha=ia>=0&&ia<a.n,hb=ib>=0&&ib<b.n;
    if(ha&&hb){if(neg)fmpq_sub(r.c[i].q,a.c[ia].q,b.c[ib].q);else fmpq_add(r.c[i].q,a.c[ia].q,b.c[ib].q);}
    else if(ha)r.c[i]=a.c[ia];else if(hb){if(neg)fmpq_neg(r.c[i].q,b.c[ib].q);else r.c[i]=b.c[ib];}}
  norm(r);return r;}
static inline S operator+(const S&a,const S&b){return addsub(a,b,false);}
static inline S operator-(const S&a,const S&b){return addsub(a,b,true);}
static inline S operator-(const S&a){S z;return addsub(z,a,true);}
static inline S operator*(const S&a,const S&b){S r;if(a.v==INF||b.v==INF)return r;r.v=a.v+b.v;r.n=std::min(a.n,b.n);r.c.resize(r.n);
  for(int i=0;i<r.n;i++){if(a.c[i].z())continue;for(int j=0;i+j<r.n;j++)if(!b.c[j].z())fmpq_addmul(r.c[i+j].q,a.c[i].q,b.c[j].q);}
  return r;}
static inline S sinv(const S&a){CHECK(a.n>0,"inverse of zero jet v=%d",a.v);S r;r.v=-a.v;r.n=a.n;r.c.resize(a.n);QQ i0;fmpq_inv(i0.q,a.c[0].q);r.c[0]=i0;
  for(int k=1;k<a.n;k++){QQ s;for(int i=1;i<=k;i++)fmpq_addmul(s.q,a.c[i].q,r.c[k-i].q);fmpq_mul(s.q,s.q,i0.q);fmpq_neg(r.c[k].q,s.q);}return r;}
static inline bool isz(const S&a){return a.n==0;}
static inline bool exact0(const S&a){return a.v==INF;}
static inline int val(const S&a){return a.v;}
static inline int prec(const S&a){return a.v==INF?INF:a.v+a.n;}
static std::string out(const S&a){std::string s="["+std::to_string(a.v);for(int i=0;i<a.n;i++){char*t=fmpq_get_str(NULL,10,a.c[i].q);s+=std::string(",\"")+t+"\"";flint_free(t);}return s+"]";}
static inline S sq(i64 a,i64 b){return si(a)*sinv(si(b));}
static inline S operator/(const S&a,const S&b){return a*sinv(b);}
