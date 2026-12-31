#include "transfer.hpp"

void low_frequency_bound(Z l) {
    Z box=inflate(l,R);
    B L=34*dec(4),H=35*dec(4);
    check(box.re()>8*dec(6) && box.re()<12*dec(6) && box.im()>L && mag(box)<H,"frequency disk");
    B r=1000,c=6,D=9*c*r*r;
    check(expBall(6/(L*r))<c && k5>B(4)/5,"endpoint for comparison");
    B column=c*125/(r*r*r)+D/(125*sq(k5));
    check(column<1000000 && (column+5*(D/125+H*column)/k5)/4<1000000,"comparison");
    check(H*H*6*1000000*expBall(11)<M0,"matching sup");
}
int main(){
    std::printf("FLINT %s  Arb bits %ld\n",flint_version,prec);
    Z z=parse("0.000009944254122562306340324993580753879658",
              "0.003413962220508347532341074243111876279444");
    show("analytic center",z);
    low_frequency_bound(z);
    B delta=dec(28);
    Z a=shoot(z);
    check(mag(a)<dec(38),"center cancellation");
    Z b=shoot(z+delta), slope=(b-a)/delta;
    show("secant",slope);
    Z derivative=inflate(slope,remainder(delta)/delta);
    show("derivative at center",derivative);
    check(derivative.im()< -46000 && derivative.im()> -49000,"simple slope");
    for(int n:{16,20,25,32,38,42}){
       check(winding(a,slope,delta,dec(n),0)==1,"one winding");
       check(winding(a,slope,delta,dec(n),3)==0,"control winding");
    }
    puts("winding PASS");
    flint_cleanup();
    return 0;
}
