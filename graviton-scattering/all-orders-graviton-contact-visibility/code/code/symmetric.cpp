// Closed formula after permutation averaging. Ten unordered triples, no quadrature.
#include <flint/arb.h>
#include <cstdio>
#include <cstdlib>
static void emit(const char* label,arb_t x,slong p){
    if(arb_rel_accuracy_bits(x)<p-24)std::exit(2);
    std::printf("%s ",label);arb_printn(x,p==256?70:146,0);std::puts("");
}
void measure(slong p) {
    std::printf("precision %ld bits\n",(long)p);
    arb_ptr a=_arb_vec_init(10);
    auto I=a,J=a+1,base=a+2,e=a+3,tmp=a+4,s1=a+5,s2=a+6,L=a+7,t=a+8,k=a+9;
    arb_const_pi(base,p);arb_mul_ui(base,base,2,p);arb_div_ui(base,base,3,p);arb_sqrt(base,base,p);
    long b[]={-9,0,13},w[]={-4,10,7};
    for(int r=0;r<3;r++)for(int s=r;s<3;s++)for(int u=s;u<3;u++){
        long sum=b[r]+b[s]+b[u], x=sum-3*b[r],y=sum-3*b[s],z=sum-3*b[u];
        long mult=r==u?1:(r==s||s==u?3:6), pair=x*y+y*z+x*z;
        // d_i = x_i/30, half negative squared spread = sum_{i<j} d_i d_j
        arb_set_si(e,pair);arb_div_ui(e,e,900,p);arb_exp(e,e,p);
        arb_mul(e,e,base,p);arb_mul_si(e,e,-mult*w[r]*w[s]*w[u]*x*y*z,p);
        arb_div_ui(e,e,27000000,p);arb_add(I,I,e,p);
        arb_mul_si(tmp,e,3600+pair,p);arb_div_ui(tmp,tmp,2700,p);arb_add(J,J,tmp,p);
    }
    arb_mul_si(s1,J,-2,p);arb_mul_si(s2,I,-2,p);arb_hypot(L,s1,s2,p);
    arb_sqrt_ui(tmp,2,p);arb_mul(L,L,tmp,p);
    arb_one(k);arb_mul_2exp_si(k,k,-80);
    arb_set_ui(t,126);arb_div_ui(t,t,5,p);
    arb_mul(e,t,k,p);arb_exp(e,e,p);
    for(int i=0;i<4;i++)arb_mul(e,e,t,p);
    arb_mul(e,e,tmp,p);arb_mul(e,e,k,p);arb_div_ui(e,e,24,p);
    emit("I1",I,p);emit("I2",J,p);emit("sigma1",s1,p);emit("sigma2",s2,p);
    emit("limit_F",L,p);emit("majorant_at_2^-80",e,p);
    arb_set_str(tmp,"1.9657e-20",p);
    if(!arb_lt(e,tmp)||!arb_is_positive(L))std::exit(3);
    _arb_vec_clear(a,10);
}
int main(){flint_set_num_threads(1);measure(256);measure(512);flint_cleanup();}
