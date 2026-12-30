#include "series.hpp"
#include <flint/arb.h>
struct Ball{
    arb_t x;
    Ball(long n=0){arb_init(x);arb_set_si(x,n);}
    Ball(const Ball& b):Ball(){arb_set(x,b.x);}
    Ball& operator=(const Ball& b){arb_set(x,b.x);return *this;}
    ~Ball(){arb_clear(x);}
    friend Ball operator+(const Ball&a,const Ball&b){Ball c;arb_add(c.x,a.x,b.x,320);return c;}
    friend Ball operator-(const Ball&a,const Ball&b){Ball c;arb_sub(c.x,a.x,b.x,320);return c;}
    friend Ball operator*(const Ball&a,const Ball&b){Ball c;arb_mul(c.x,a.x,b.x,320);return c;}
    friend Ball operator/(const Ball&a,const Ball&b){Ball c;assert(!arb_contains_zero(b.x));arb_div(c.x,a.x,b.x,320);return c;}
};
int main(){
    Ball H;arb_add_error_2exp_si(H.x,-100);
    Ball small(1);arb_mul_2exp_si(small.x,small.x,-80);
    for(int l=2;l<=64;l++){
        // Gamma(C)/(h Gamma(A-1)Gamma(B-1)), factoring the three zero factors.
        auto shifted=[&](int n,int m){
            Ball u=m*H/(1+H),gamma(1);
            // |log Gamma(1+u)| <= 2|u|, |u| <= 2^-92 for this box
            arb_add_error_2exp_si(gamma.x,-90);
            for(int j=1;j<=n;j++)gamma=gamma/(u-j);
            return gamma;
        };
        Ball pre=Ball(l+1)*(l-1)/(Ball(2*l)*(1+H))*shifted(2*l,2*l)/
                    (shifted(l+2,l+1)*shifted(l-1,l-1));
        Ball F(1),term(1);
        for(int i=1;i<=l-2;i++){
            term=term*(i-2-l)*(i+1-l)/(Ball(i-1-2*l)*i);
            F=F+term;
        }
        Ball exact=Ball(1-l*l)/(2*l),d=pre/F-exact;
        assert(arb_contains_zero(d.x)&&arb_lt(d.x,small.x)&&arb_gt(d.x,(0-small).x));
        cout<<l<<" "<<(Q(1-l*l)/(2*l)).str()<<" radius<2^-80"<<endl;
    }
}
