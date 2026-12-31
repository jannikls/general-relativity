/* Integrate all 27 ordered Gaussian triples by normal moments. No quadrature. */
#ifdef NDEBUG
#error "Verification requires active assertions"
#endif
#include <flint/arb.h>
#include <flint/arb_poly.h>
#include <stdio.h>
#include <assert.h>
static void show(const char *s,arb_t a,slong prec){
    printf("%s ",s);arb_printn(a,prec==256?65:140,0);puts("");
    assert(arb_rel_accuracy_bits(a)>prec-36);
}
static void check(slong prec){
    const slong shift[]={0,13,-9}, amp[]={10,7,-4};
    arb_t t,mu,x,y,z,norm,i1,i2,c1,c2,moment,s,weight;
    arb_poly_t pol,lin,q;
    arb_init(t);arb_init(mu);arb_init(x);arb_init(y);arb_init(z);
    arb_init(norm);arb_init(i1);arb_init(i2);arb_init(c1);arb_init(c2);
    arb_init(moment);arb_init(s);arb_init(weight);
    arb_poly_init(pol);arb_poly_init(lin);arb_poly_init(q);
    arb_const_pi(norm,prec);arb_mul_ui(norm,norm,2,prec);arb_div_ui(norm,norm,3,prec);
    arb_sqrt(norm,norm,prec);
    for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){
        int id[]={a,b,c};
        arb_set_si(mu,shift[a]+shift[b]+shift[c]);arb_div_ui(mu,mu,30,prec);
        for(int type=0;type<2;type++){
            arb_poly_one(pol);arb_zero(s);
            for(int j=0;j<3;j++){
                arb_set_si(t,shift[id[j]]);arb_div_ui(t,t,10,prec);arb_sub(x,mu,t,prec);
                arb_addmul(s,x,x,prec);
                arb_one(y);arb_poly_set_coeff_arb(lin,1,y);arb_poly_set_coeff_arb(lin,0,x);
                if(type&&j){
                    arb_poly_mul(q,lin,lin,prec);
                    arb_mul(t,x,x,prec);arb_sub_ui(t,t,1,prec);arb_poly_set_coeff_arb(q,0,t);
                } else arb_poly_neg(q,lin);
                arb_poly_mul(pol,pol,q,prec);
            }
            arb_mul_2exp_si(s,s,-1);arb_neg(s,s);arb_exp(weight,s,prec);
            arb_mul_si(weight,weight,amp[a]*amp[b]*amp[c],prec);arb_div_ui(weight,weight,1000,prec);
            arb_set(moment,norm);arb_zero(z);
            for(slong j=0;j<=arb_poly_degree(pol);j+=2){
                arb_poly_get_coeff_arb(t,pol,j);arb_addmul(z,t,moment,prec);
                arb_mul_ui(moment,moment,j+1,prec);arb_div_ui(moment,moment,3,prec);
            }
            arb_addmul(type?i2:i1,z,weight,prec);
        }
    }
    printf("precision %ld bits; 27 triples per integral\n",(long)prec);
    show("I1",i1,prec);show("I2",i2,prec);
    arb_mul_si(c1,i2,-2,prec);arb_mul_si(c2,i1,-2,prec);
    show("sigma1",c1,prec);show("sigma2",c2,prec);
    arb_mul(x,c1,c1,prec);arb_addmul(x,c2,c2,prec);arb_mul_ui(x,x,2,prec);arb_sqrt(x,x,prec);
    show("limit_F",x,prec);
    arb_mul_ui(t,x,1000000,prec);arb_set_si(y,1123879);arb_set_si(z,1123880);
    assert(arb_gt(t,y)&&arb_lt(t,z));
    /* Bound on the error in the ratio at k=2^-80 from the Volterra series */
    arb_set_si(t,126);arb_div_ui(t,t,5,prec);arb_mul_2exp_si(y,t,-80);
    arb_exp(y,y,prec);arb_pow_ui(t,t,4,prec);arb_mul(t,t,y,prec);
    arb_sqrt_ui(z,2,prec);arb_mul(t,t,z,prec);arb_div_ui(t,t,24,prec);
    arb_mul_2exp_si(t,t,-80);show("majorant_at_2^-80",t,prec);
    arb_clear(t);arb_clear(mu);arb_clear(x);arb_clear(y);arb_clear(z);
    arb_clear(norm);arb_clear(i1);arb_clear(i2);arb_clear(c1);arb_clear(c2);
    arb_clear(moment);arb_clear(s);arb_clear(weight);
    arb_poly_clear(pol);arb_poly_clear(lin);arb_poly_clear(q);
}
int main(void){
    printf("FLINT %s\n",flint_version);
    flint_set_num_threads(1);check(256);check(512);flint_cleanup();
    return 0;
}
