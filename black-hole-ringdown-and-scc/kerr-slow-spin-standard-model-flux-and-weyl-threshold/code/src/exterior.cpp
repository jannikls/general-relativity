#include "ball.hpp"
#include <fstream>
#include <sstream>
using namespace std;
A q(int a,int b=1){return A(a)/b;}
A lower(A x){return -up(-x);}
A smaller(A a,A b){return -hi(-a,-b);}
A show(const char* label,A a){printf("%s ",label);a.print(21);puts("");return a;}
A moment(int n,A c,A x){
 if(!n)return exp(-c*x)/c;
 return (pow(x,n)*exp(-c*x)+n*moment(n-1,c,x))/c;
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);setbuf(stdout,nullptr);printf("FLINT %s bits %ld workers 1\n",FLINT_VERSION,prec);
 const A K=160,tail=show("tail",pow(A(10),10)*pow(K,4)*exp(-K/2)/(1-16*exp(-K/2)));
 const A mass=show("mass",sqrt(exp(A(1))*(4050+200)/(2*pi())));
 const A J=2*mass/(4*sq(pi())),p0=q(1,50);
 A small=show("small_p",J*4*sq(p0)*sqrt(p0)/5/12);
 A th=show("large_t",J*4*sq(A(54))*sqrt(A(54))/5*2*moment(1,2*pi(),4)/(1-exp(-8*pi())));
 A c=q(93,2000);
 check(sqrt(pow(2*c,3))<2*sq(q(12,50))/4-q(11,100000),"cubic lower");
 A large=show("large_p",J*24*2/sqrt(A(24))*exp(576*c)*moment(2,48*c,24));
 A F=show("first_charge",small+th+large+tail);
 A s=q(3,250),b0=q(1,200);
 auto integ=[&](A U){return U*exp(1+8*b0/U+sq(64/U)/(2*U));};
 A low=show("small_b",pow(b0,3)/3/sq(pi())*(integ(363)/(2*pi())+31*exp(A(-16))*integ(4050)));
 A hot=show("t_above_30",2*K*sq(K)*exp(A(13))*30/(exp(60*pi())-1)/sq(pi()));
 A D=0,B=0;
 int edges[]={0,32,64,100,130,160};
 for(int j=0;j<5;j++){
  A cap=edges[j+1],E=2*cap*sqrt(cap),R=j==0?1/(2*pi()):31*exp(-A(edges[j])/2);
  A h=R*exp(s*(E+128)+1/(4*s)+s*sq(64*s+32)/2)/(s*sq(pi()));
  D=D+2*pow(A(16),3)/3*h*exp(A(-60));
  B=B+h*2*moment(7,q(128,5),4)/16;
 }
 show("large_delta",D);show("large_b",B);
 A G=show("second_charge",D+B+hot+low+tail);
 check(F<q(10,1000000)&&G<q(1,1000000),"exterior charges");
 A clip=show("translated_t_above_4_within",2*mass*120*576*4/(exp(8*pi())-1)/(2*sq(pi())));
 check(G+clip<q(20,1000000),"combined translated");
 puts("exterior PASS");
}
