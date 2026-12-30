// Scalar types for the Laurent calculation. (1) Fp: 62-bit Montgomery field.
// (2) Lau: truncated Laurent series in h over Fp with tracked absolute precision.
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
typedef uint64_t u64; typedef __uint128_t u128; typedef int64_t i64;
#define CHECK(c,...) do{ if(!(c)){ fprintf(stderr,"CHECK failed %s:%d: %s ",__FILE__,__LINE__,#c); fprintf(stderr,__VA_ARGS__); fprintf(stderr,"\n"); std::exit(3);} }while(0)
static u64 PR=0, NI=0, R1=0, R2=0;
static inline u64 redc(u128 t){ u64 m=(u64)t*NI; u64 r=(u64)((t+(u128)m*PR)>>64); return r>=PR?r-PR:r; }
static void setprime(u64 p){ PR=p; u64 x=1; for(int i=0;i<6;i++) x*=2-p*x; NI=-x; R1=(u64)(((u128)1<<64)%p); R2=(u64)((u128)R1*R1%p); }
struct Fp{ u64 a; };
static inline Fp fadd(Fp x,Fp y){u64 s=x.a+y.a; return {s>=PR?s-PR:s};}
static inline Fp fsub(Fp x,Fp y){return {x.a>=y.a?x.a-y.a:x.a+PR-y.a};}
static inline Fp fmul(Fp x,Fp y){return {redc((u128)x.a*y.a)};}
static inline Fp fint(i64 n){ i64 m=n%(i64)PR; if(m<0)m+=PR; return {redc((u128)(u64)m*R2)};}
static inline u64 fout(Fp x){return redc(x.a);}
static Fp fpow(Fp b,u64 e){Fp r{R1};while(e){if(e&1)r=fmul(r,b);b=fmul(b,b);e>>=1;}return r;}
static Fp finv(Fp x){CHECK(x.a!=0,"inverse of 0");return fpow(x,PR-2);}
#ifndef KH
#define KH 9
#endif
static const int INF=100000;
#ifdef EVALMODE
struct S{ Fp x; S():x{0}{} };
static Fp H0;
static inline S si(i64 n){S r;r.x=fint(n);return r;}
static inline S sh(){S r;r.x=H0;return r;}
static inline S operator+(const S&a,const S&b){S r;r.x=fadd(a.x,b.x);return r;}
static inline S operator-(const S&a,const S&b){S r;r.x=fsub(a.x,b.x);return r;}
static inline S operator-(const S&a){S r;r.x=fsub(Fp{0},a.x);return r;}
static inline S operator*(const S&a,const S&b){S r;r.x=fmul(a.x,b.x);return r;}
static inline S sinv(const S&a){S r;r.x=finv(a.x);return r;}
static inline bool isz(const S&a){return a.x.a==0;}
static inline bool exact0(const S&a){return a.x.a==0;}
static inline int val(const S&a){return a.x.a?0:INF;}
static inline int prec(const S&){return INF;}
static std::string out(const S&a){return "[0,"+std::to_string(fout(a.x))+"]";}
#else
// value = sum_{i<n} c[i] h^{v+i} + O(h^{v+n});  n==0: O(h^v), v==INF exact zero
struct S{ int v,n; Fp c[KH]; S():v(INF),n(0){} };
static inline void norm(S&r){int d=0;while(d<r.n&&r.c[d].a==0)d++; if(d){for(int i=d;i<r.n;i++)r.c[i-d]=r.c[i]; r.n-=d; r.v+=d;}}
static inline S si(i64 n){S r;if(n==0)return r;r.v=0;r.n=KH;r.c[0]=fint(n);for(int i=1;i<KH;i++)r.c[i]=Fp{0};return r;}
static inline S sh(){S r=si(1);r.v=1;return r;}
static inline S addsub(const S&a,const S&b,bool neg){
  if(b.v==INF)return a;
  if(a.v==INF){ if(!neg)return b; S r=b;for(int i=0;i<r.n;i++)r.c[i]=fsub(Fp{0},r.c[i]);return r;}
  S r;int hi=std::min(a.v+a.n,b.v+b.n);int lo=std::min(a.v,b.v); if(lo>hi)lo=hi;
  int n=hi-lo; if(n>KH){n=KH;} r.v=lo;r.n=n;
  for(int i=0;i<n;i++){int ia=lo+i-a.v,ib=lo+i-b.v;Fp x=(ia>=0&&ia<a.n)?a.c[ia]:Fp{0};Fp y=(ib>=0&&ib<b.n)?b.c[ib]:Fp{0};r.c[i]=neg?fsub(x,y):fadd(x,y);}
  norm(r);return r;}
static inline S operator+(const S&a,const S&b){return addsub(a,b,false);}
static inline S operator-(const S&a,const S&b){return addsub(a,b,true);}
static inline S operator-(const S&a){S z;return addsub(z,a,true);}
static inline S operator*(const S&a,const S&b){S r;if(a.v==INF||b.v==INF)return r;r.v=a.v+b.v;r.n=std::min(a.n,b.n);
  for(int k=0;k<r.n;k++){u128 t=0;Fp s{0};for(int i=0;i<=k;i++){ if(a.c[i].a&&b.c[k-i].a) s=fadd(s,fmul(a.c[i],b.c[k-i]));}r.c[k]=s;}
  return r;}
static inline S sinv(const S&a){CHECK(a.n>0,"inverse of zero jet v=%d",a.v);S r;r.v=-a.v;r.n=a.n;Fp i0=finv(a.c[0]);r.c[0]=i0;
  for(int k=1;k<a.n;k++){Fp s{0};for(int i=1;i<=k;i++)s=fadd(s,fmul(a.c[i],r.c[k-i]));r.c[k]=fsub(Fp{0},fmul(s,i0));}return r;}
static inline bool isz(const S&a){return a.n==0;}
static inline bool exact0(const S&a){return a.v==INF;}
static inline int val(const S&a){return a.v;}
static inline int prec(const S&a){return a.v==INF?INF:a.v+a.n;}
static std::string out(const S&a){std::string s="["+std::to_string(a.v);for(int i=0;i<a.n;i++)s+=","+std::to_string(fout(a.c[i]));return s+"]";}
#endif
static inline S sq(i64 a,i64 b){return si(a)*sinv(si(b));}
static inline S operator/(const S&a,const S&b){return a*sinv(b);}
