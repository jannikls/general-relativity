#include "kernel.hpp"
// Adverse scalar endpoints used to sum all three infinite remainders.
int main(int argc,char**argv){
  check(argc==2,"argument count");
  check(std::string(argv[1])=="256"||std::string(argv[1])=="512","precision");
 prec=atoi(argv[1]);printf("FLINT %s %ld bits\n",FLINT_VERSION,prec);
 A d=q(35,37),a=q(12,37),W=q(189,1000),r=q(133,1000),z=130,b=q(9,10)*z;
 auto report=[](const char* key,A x,int digits){printf("%s ",key);x.print(15);puts("");check(x<pow(A(10),-digits),key);};
 check(W<q(1,50)/sq(a)&&z*z<43000*sqrt(W*d),"min Z");
 check(q(899,100)<d/sq(a)&&1/(8*d)<r&&12*a<4&&(15+3*sq(a))/2<8,"barrier domain");
 check(q(81,100)<1-q(23,4)/sq(z)-4*r/z-8*sq(r),"b floor");
 check(0<(2*b-3)&&((2*b+3)*(2*b+1))/((2*b-3)*(2*b-1)*sqrt(1-4/sq(b)))<2*pi(),"prefactor");
 check((6*pi()+1)*r+q(18,10)*log(exp(A(1))*r/q(36,10)) < q(-12,10),"high Z slope");
 check(q(1,5)<pi()*(4*W-q(24,35)) && 1/pi() < 1-exp(-q(2,5)),"trace denominator");
 check(pow(A(1200),3)<sq(A(43000))&&4*exp(-q(2,5)*78)<1,"dyadic ratios");
 check(exp(A(1))*(sqrt(A(30))*(1+4*sqrt(A(30))/43000)+1/q(43000))/2<9,"mass high E");
 report("energy",2*9*43100*(exp(A(-156))+exp(A(-204))),46);
 check(20<q(1,50)*4800&&sq(q(98,100))<q(98,100),"IR barrier");
 check((6*pi()+1)/69+q(196,100)*log(exp(A(1))/(4*q(98,100)*69))< -1,"IR slope");
 check(a*exp(A(1))*(2+3/q(4800))/4<1&&4*exp(-q(2,5)*69)<1,"IR series");
 report("infrared",2*4800*exp(A(-69)),23);
 check(q(97,100)*30<30-q(24,35)&&2/(d*(1+d))+q(24,35)/30<q(11,10)+q(1,100),"tail t");
 check(q(111,300)<q(44,100)&&43025<50*30*30&&70<8*d/sq(a),"tail domains");
 check(exp(A(1))*(1+4/(3*30)+1/q(43025))/2<2,"tail mass");
 check(4*30<exp((pi()*q(97,100)-q(27,10))*30)&&2*30<exp((2*pi()*q(97,100)-5)*30),"thermal U");
 report("integrated U",500*pow(A(30),3)*exp(A(-150))/q(49,10),40);
 puts("PASS");
}
