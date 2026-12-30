#include <flint/arb.h>
int counted=0;
struct Ball {
    arb_t b[2];
    Ball(){LOOP(i,2)arb_init(b[i]);}
    explicit Ball(const Q& q):Ball(){LOOP(i,2)arb_set_fmpq(b[i],q.a,256<<i);}
    Ball(const Ball& rhs):Ball(){LOOP(i,2)arb_set(b[i],rhs.b[i]);}
    Ball& operator=(Ball rhs){LOOP(i,2)arb_swap(b[i],rhs.b[i]);return *this;}
    ~Ball(){LOOP(i,2)arb_clear(b[i]);}
    void acc(const Q& p,const Q& q,bool subtract){
        if(!p||!q)return;
        Ball x(p),y(q);
        LOOP(i,2){
            if(subtract)arb_submul(b[i],x.b[i],y.b[i],256<<i);
            else arb_addmul(b[i],x.b[i],y.b[i],256<<i);
        }
    }
    void operator+=(const Ball& x){LOOP(i,2)arb_add(b[i],b[i],x.b[i],256<<i);}
    friend Ball operator*(const Ball& x,const Ball& y){
        Ball z;LOOP(i,2)arb_mul(z.b[i],x.b[i],y.b[i],256<<i);return z;
    }
    void verify(const Q& q)const{
        LOOP(i,2){
            assert(arb_is_finite(b[i])&&arb_contains_fmpq(b[i],q.a));
            assert(mag_cmp_2exp_si(arb_radref(b[i]),i?-320:-80)<0);
            if(q)assert(!arb_contains_zero(b[i]));
        }
        counted++;
    }
};
