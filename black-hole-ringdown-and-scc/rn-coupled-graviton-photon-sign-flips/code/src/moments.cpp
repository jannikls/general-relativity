#include "real.hpp"
R moment(int n){
 R z,f;arb_zeta_ui(z.z,n+1,prec);arb_fac_ui(f.z,n,prec);
 return f*z/power(2*pi(),n+1);
}
int main(){
 for(int bits:{256,512}){
  prec=bits;
  R a=moment(5),b=moment(7),c=moment(9);
  R k=-(12*a+20*b+8*c)/(9*sq(pi()));
  R exact=-R(59)/(5544*sq(pi()));
  need(arb_overlaps(k.z,exact.z)&&k<0,"moment mismatch");
  printf("%d %s %s %s %s\n",bits,a.str(40).c_str(),b.str(40).c_str(),c.str(40).c_str(),k.str(bits==256?65:130).c_str());
 }
}
