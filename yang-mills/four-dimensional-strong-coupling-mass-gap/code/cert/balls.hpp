#pragma once
#include <flint/arb.h>
#include <flint/fmpz.h>
#include <string>
#include <stdexcept>
#include <vector>
static slong precision;
void require(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
struct Arb {
    arb_t v;
    Arb(long n=0){arb_init(v);arb_set_si(v,n);}
    Arb(const Arb& a){arb_init(v);arb_set(v,a.v);}
    Arb& operator=(const Arb& a){arb_set(v,a.v);return *this;}
    ~Arb(){arb_clear(v);}
    std::string canonical(unsigned digits) const {
        require(arb_is_finite(v),"finite interval");
        Arb scale,tmp;
        fmpz_t z;
        fmpz_init(z);fmpz_set_ui(z,10);fmpz_pow_ui(z,z,digits);
        arb_mul_fmpz(tmp.v,v,z,ARF_PREC_EXACT);
        arf_t a,b;arf_init(a);arf_init(b);
        arb_get_interval_arf(a,b,tmp.v,ARF_PREC_EXACT);
        auto endpoint=[&](const arf_t x,arf_rnd_t mode){
            arf_get_fmpz(z,x,mode);
            char *raw=fmpz_get_str(nullptr,10,z);
            std::string s(raw);flint_free(raw);return s;
        };
        std::string result="["+endpoint(a,ARF_RND_FLOOR)+","+endpoint(b,ARF_RND_CEIL)+"]e-"+std::to_string(digits);
        arf_clear(a);arf_clear(b);fmpz_clear(z);return result;
    }
};
Arb operator+(const Arb& a,const Arb& b){Arb y;arb_add(y.v,a.v,b.v,precision);return y;}
Arb operator-(const Arb& a,const Arb& b){Arb y;arb_sub(y.v,a.v,b.v,precision);return y;}
Arb operator-(const Arb& a){Arb y;arb_neg(y.v,a.v);return y;}
Arb operator*(const Arb& a,const Arb& b){Arb y;arb_mul(y.v,a.v,b.v,precision);return y;}
Arb operator/(const Arb& a,const Arb& b){Arb y;arb_div(y.v,a.v,b.v,precision);return y;}
bool operator>(const Arb& a,const Arb& b){return arb_gt(a.v,b.v);}
bool operator<(const Arb& a,const Arb& b){return arb_lt(a.v,b.v);}
Arb power(const Arb& a,unsigned n){Arb y;arb_pow_ui(y.v,a.v,n,precision);return y;}
