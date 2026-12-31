#include "ball.hpp"
int main(int argc,char**argv){
 prec=atoi(argv[1]);
 printf("FLINT %s bits %ld workers 1\n",FLINT_VERSION,prec);
 A x=2*pi()*4432/100000;
 A v=x*exp(1+x)-1;check(0<v,"Fermi maximum");
 printf("Fermi convexity margin ");v.print(20);puts("");
 A z;arb_zeta_ui(z.a,3,prec);
 A B=-z/(8*pow(pi(),5)),F=3*B/4;
 printf("Bose ");B.print(50);printf(" Weyl ");F.print(50);puts("");
 check(ab(4*F-3*B)<pow(A(10),-60),"ratio");
 check(sqrt(exp(A(1))/(2*pi()))<A(659)/1000,"heat constant");
 check(30<12*12-53*sqrt(A(12))*60/100,"translated corner");
 check(pow(A(10),9)<sq(A(530))*3600,"seam");
 puts("extra PASS");
}
