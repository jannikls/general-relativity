#include <initializer_list>
// Direct Arb gamma calls on positive arguments. Cancel the integer factorials
// with Vandermonde's value analytically. No log-Gamma tail estimate required.
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <cassert>
#include <cstdio>
constexpr slong prec=384;
void ratio(arb_t out, int n, int slope, const arb_t t) {
    arb_t u,b;
    arb_init(u); arb_init(b);
    arb_mul_ui(u,t,slope,prec);
    arb_add_ui(b,u,1,prec);
    arb_hypgeom_gamma(out,b,prec);
    for(int j=1;j<=n;j++){
        arb_div_ui(b,u,j,prec);
        arb_neg(b,b); arb_add_ui(b,b,1,prec);
        arb_div(out,out,b,prec);
    }
    arb_clear(u);arb_clear(b);
}
int main(){
    flint_set_num_threads(1);
    arb_t h,s,t,a,b,c,d,limit;
    for(auto x:{h,s,t,a,b,c,d,limit})arb_init(x);
    arb_add_error_2exp_si(h,-100);arb_add_ui(s,h,1,prec);arb_div(t,h,s,prec);
    arb_one(limit);arb_mul_2exp_si(limit,limit,-80);
    for(int l=2;l<=64;l++){
        ratio(a,2*l,2*l,t); ratio(b,l+2,l+1,t); ratio(c,l-1,l-1,t);
        arb_mul(d,b,c,prec);arb_mul(d,d,s,prec);arb_div(d,a,d,prec);
        arb_sub_ui(d,d,1,prec);arb_mul_si(d,d,1-l*l,prec);arb_div_ui(d,d,2*l,prec);
        assert(arb_contains_zero(d));arb_abs(d,d);assert(arb_lt(d,limit));
    }
    puts("Arb 384 bits, 63 boxes, absolute deviation < 2^-80");
    for(auto x:{h,s,t,a,b,c,d,limit})arb_clear(x);
    flint_cleanup();
}
