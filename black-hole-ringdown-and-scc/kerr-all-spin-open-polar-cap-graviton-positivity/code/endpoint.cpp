// Compare the actual midpoint (not a printed decimal) with 1/100 exactly.
#include "src/kernel.hpp"
int main(){
 for(int bits: {256,512}) {
  prec=bits;
  A start=mid(exp(log(A(100))*0/33)/100);
  prec=bits+64;
  A difference=100*start-1;
  std::printf("%d: 100*edge - 1 = ",bits);
  difference.print();std::puts("");
  check(arb_is_nonpositive(difference.a),"gap at 0.01");
 }
}
