#include <mpfr.h>
struct R {
 mpfr_t z;
 R(){mpfr_init2(z,224);mpfr_set_zero(z,1);}
 R(int i):R(){mpfr_set_si(z,i,MPFR_RNDN);}
 R(double i):R(){mpfr_set_d(z,i,MPFR_RNDN);}
 R(const R&b):R(){mpfr_set(z,b.z,MPFR_RNDN);}
 R(R&&b):R(){mpfr_swap(z,b.z);}
 R& operator=(R b){mpfr_swap(z,b.z);return *this;}
 ~R(){mpfr_clear(z);}
 R operator-()const{R a;mpfr_neg(a.z,z,MPFR_RNDN);return a;}
 R& operator+=(const R&b){mpfr_add(z,z,b.z,MPFR_RNDN);return *this;}
 R& operator-=(const R&b){mpfr_sub(z,z,b.z,MPFR_RNDN);return *this;}
 R& operator*=(const R&b){mpfr_mul(z,z,b.z,MPFR_RNDN);return *this;}
 R& operator/=(const R&b){mpfr_div(z,z,b.z,MPFR_RNDN);return *this;}
};
#define B(op,func) R operator op(const R&a,const R&b){R c;mpfr_##func(c.z,a.z,b.z,MPFR_RNDN);return c;}
B(+,add) B(-,sub) B(*,mul) B(/,div)
#define C(op) bool operator op(const R&a,const R&b){return mpfr_cmp(a.z,b.z) op 0;}
C(<) C(>) C(==) C(!=) C(<=)
#define U(name,func) R name(const R&a){R b;mpfr_##func(b.z,a.z,MPFR_RNDN);return b;}
U(sqrtq,sqrt) U(fabsq,abs) U(sinq,sin) U(cosq,cos) U(acosq,acos) U(logq,log) U(expq,exp) U(expm1q,expm1)
R strtoflt128(const char*s,void*){R x;mpfr_set_str(x.z,s,10,MPFR_RNDN);return x;}
R ldexpq(R a,int n){mpfr_mul_2si(a.z,a.z,n,MPFR_RNDN);return a;}
