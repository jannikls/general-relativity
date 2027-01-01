// file: num.hpp
// 256-bit complex arithmetic (FLINT nfloat) + bivariate Taylor jets in (r,x)
#pragma once
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/arf.h>
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <flint/gr.h>
#include <flint/nfloat.h>
#include <vector>
#include <string>
#include <cstring>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#ifndef LIMBS
#define LIMBS 4
#endif
#include <pthread.h>
#include <functional>
// Evaluate each worker in sequence. Use a large main stack.
struct Thr {
  explicit Thr(std::function<void()> job){job();}
  void join(){}
};
typedef std::complex<double> cd;
inline gr_ctx_struct* CT(){ static gr_ctx_t c; static bool ok=false; if(!ok){ nfloat_complex_ctx_init(c,64*LIMBS,0); ok=true;} return c; }
inline gr_ctx_struct* CR(){ static gr_ctx_t c; static bool ok=false; if(!ok){ nfloat_ctx_init(c,64*LIMBS,0); ok=true;} return c; }
struct Z{
  ulong d[2*(LIMBS+2)];
  Z(){ nfloat_complex_zero(d,CT()); }
  Z(long a){ nfloat_complex_set_si(d,a,CT()); }
  Z(int a){ nfloat_complex_set_si(d,(slong)a,CT()); }
  Z(double a){ setd(a,0);} 
  Z(cd a){ setd(a.real(),a.imag()); }
  void setd(double a,double b){ arf_t t; arf_init(t); arf_set_d(t,a); nfloat_set_arf(d,t,CR()); arf_set_d(t,b); nfloat_set_arf(d+LIMBS+2,t,CR()); arf_clear(t);} 
  bool zero()const{ return NFLOAT_COMPLEX_IS_ZERO(d,CT()); }
};
inline Z operator+(const Z&a,const Z&b){Z c; nfloat_complex_add(c.d,a.d,b.d,CT());return c;}
inline Z operator-(const Z&a,const Z&b){Z c; nfloat_complex_sub(c.d,a.d,b.d,CT());return c;}
inline Z operator-(const Z&a){Z c; nfloat_complex_neg(c.d,a.d,CT());return c;}
inline Z operator*(const Z&a,const Z&b){Z c; nfloat_complex_mul(c.d,a.d,b.d,CT());return c;}
inline Z operator/(const Z&a,const Z&b){Z c,e; nfloat_complex_inv(e.d,b.d,CT()); nfloat_complex_mul(c.d,a.d,e.d,CT());return c;}
inline Z& operator+=(Z&a,const Z&b){ nfloat_complex_add(a.d,a.d,b.d,CT());return a;}
inline Z& operator-=(Z&a,const Z&b){ nfloat_complex_sub(a.d,a.d,b.d,CT());return a;}
inline Z& operator*=(Z&a,const Z&b){ nfloat_complex_mul(a.d,a.d,b.d,CT());return a;}
inline void toacb(acb_t o,const Z&a){ arf_t t; arf_init(t); nfloat_get_arf(t,a.d,CR()); arb_set_arf(acb_realref(o),t); nfloat_get_arf(t,a.d+LIMBS+2,CR()); arb_set_arf(acb_imagref(o),t); arf_clear(t);} 
inline Z fromacb(const acb_t o){ Z a; nfloat_set_arf(a.d,arb_midref(acb_realref(o)),CR()); nfloat_set_arf(a.d+LIMBS+2,arb_midref(acb_imagref(o)),CR()); return a;}
inline cd D(const Z&a){ arf_t t; arf_init(t); nfloat_get_arf(t,a.d,CR()); double x=arf_get_d(t,ARF_RND_NEAR); nfloat_get_arf(t,a.d+LIMBS+2,CR()); double y=arf_get_d(t,ARF_RND_NEAR); arf_clear(t); return cd(x,y);} 
// log2 magnitude, safe outside double range
inline double lg(const Z&a){ if(a.zero())return -1e300; acb_t t; acb_init(t); toacb(t,a); mag_t m; mag_init(m); acb_get_mag(m,t); double v=mag_get_d_log2_approx(m); mag_clear(m); acb_clear(t); return v; }
inline Z zsqrt(const Z&a){ acb_t t; acb_init(t); toacb(t,a); acb_sqrt(t,t,64*LIMBS); Z b=fromacb(t); acb_clear(t); return b;}
inline Z Zs(const std::string&s){ arb_t t; arb_init(t); if(arb_set_str(t,s.c_str(),64*LIMBS)){fprintf(stderr,"bad number %s\n",s.c_str());exit(3);} acb_t c; acb_init(c); arb_set(acb_realref(c),t); Z a=fromacb(c); arb_clear(t); acb_clear(c); return a;}
inline const Z& I_(){ static Z i=[]{Z z; z.setd(0,1); return z;}(); return i;}
inline Z zcospi(long p,long q){ arb_t t; arb_init(t); fmpq_t f; fmpq_init(f); fmpq_set_si(f,p,q); arb_cos_pi_fmpq(t,f,64*LIMBS); acb_t c; acb_init(c); arb_set(acb_realref(c),t); Z a=fromacb(c); arb_clear(t); acb_clear(c); fmpq_clear(f); return a;}
inline Z zpi(){ acb_t c; acb_init(c); arb_const_pi(acb_realref(c),64*LIMBS); Z a=fromacb(c); acb_clear(c); return a;}
inline std::string str(const Z&a,int n=20){ acb_t t; acb_init(t); toacb(t,a); char*p=arb_get_str(acb_realref(t),n,ARB_STR_NO_RADIUS); char*q=arb_get_str(acb_imagref(t),n,ARB_STR_NO_RADIUS); std::string s=std::string(p)+" "+q; flint_free(p); flint_free(q); acb_clear(t); return s;}
// ---- jets, total degree<=n<=6 -------------------------------------------
const int MJ=28;
inline int ix(int i,int j){int d=i+j;return d*(d+1)/2+j;}
struct J{ int n; bool nz; Z c[MJ]; J(int n_=6):n(n_),nz(false){} 
  static J cst(const Z&a,int n){J x(n);x.c[0]=a;x.nz=!a.zero();return x;} };
inline J operator+(const J&a,const J&b){ int n=std::min(a.n,b.n); J r(n); if(!a.nz&&!b.nz)return r; r.nz=true; int m=(n+1)*(n+2)/2; if(!a.nz){for(int k=0;k<m;k++)r.c[k]=b.c[k];return r;} if(!b.nz){for(int k=0;k<m;k++)r.c[k]=a.c[k];return r;} for(int k=0;k<m;k++)r.c[k]=a.c[k]+b.c[k]; return r;}
inline J operator-(const J&a){J r(a.n); r.nz=a.nz; if(a.nz){int m=(a.n+1)*(a.n+2)/2;for(int k=0;k<m;k++)r.c[k]=-a.c[k];}return r;}
inline J operator-(const J&a,const J&b){return a+(-b);}
inline J operator*(const J&a,const J&b){ int n=std::min(a.n,b.n); J r(n); if(!a.nz||!b.nz)return r; r.nz=true;
  for(int da=0;da<=n;da++)for(int ja=0;ja<=da;ja++){const Z&u=a.c[da*(da+1)/2+ja]; if(u.zero())continue; for(int db=0;db+da<=n;db++)for(int jb=0;jb<=db;jb++){const Z&v=b.c[db*(db+1)/2+jb]; if(v.zero())continue; int d=da+db; r.c[d*(d+1)/2+ja+jb]+=u*v;}} return r;}
inline J operator*(const Z&a,const J&b){J r(b.n); if(!b.nz||a.zero())return r; r.nz=true; int m=(b.n+1)*(b.n+2)/2; for(int k=0;k<m;k++)r.c[k]=a*b.c[k]; return r;}
inline J& operator+=(J&a,const J&b){ a=a+b; return a;}
inline J dr(const J&a){J r(a.n-1); if(!a.nz)return r; r.nz=true; for(int i=0;i<=r.n;i++)for(int j=0;i+j<=r.n;j++)r.c[ix(i,j)]=Z(i+1)*a.c[ix(i+1,j)]; return r;}
inline J dx(const J&a){J r(a.n-1); if(!a.nz)return r; r.nz=true; for(int i=0;i<=r.n;i++)for(int j=0;i+j<=r.n;j++)r.c[ix(i,j)]=Z(j+1)*a.c[ix(i,j+1)]; return r;}
inline J inv(const J&a){ J r(a.n); r.nz=true; Z k=Z(1)/a.c[0]; r.c[0]=k; for(int d=1;d<=a.n;d++)for(int j=0;j<=d;j++){int i=d-j; Z s; for(int p=0;p<=i;p++)for(int q=0;q<=j;q++){ if(p+q==0)continue; const Z&u=a.c[ix(p,q)]; if(u.zero())continue; s+=u*r.c[ix(i-p,j-q)]; } r.c[ix(i,j)]=-(k*s);} return r;}
inline J jsqrt(const J&a){ J r(a.n); r.nz=true; Z s0=zsqrt(a.c[0]); r.c[0]=s0; Z k=Z(1)/(s0+s0); for(int d=1;d<=a.n;d++)for(int j=0;j<=d;j++){int i=d-j; Z s=a.c[ix(i,j)]; for(int p=0;p<=i;p++)for(int q=0;q<=j;q++){ if(p+q==0||p+q==d)continue; s-=r.c[ix(p,q)]*r.c[ix(i-p,j-q)]; } r.c[ix(i,j)]=s*k;} return r;}
