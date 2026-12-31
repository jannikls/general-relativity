#include "base.hpp"
int main(int argc,char**argv){
 init(argc,argv);
 A R=q(1,100),C[6]={1},E[6]={0};
 auto a=[](int j){return q(999,1000)*j;};
 auto b=[](int j){return q(14001,1000)+4*abs(3-2*j);};
 auto db=[](int j){return A(abs(2*j*(j-3)+3))+q(3,2)*abs(3-2*j);};
 auto c=[](int j){return abs(j-3)*(A(abs(j-1))+q(3,2));};
 A W=1,D=0,F=0,G=0,U=0;
 for(int j=1;j<=5;j++){
   C[j]=(b(j-1)*C[j-1]+(j>1?c(j-2)*C[j-2]:A(0)))/a(j);
   E[j]=(9*j*C[j]+db(j-1)*C[j-1]+b(j-1)*E[j-1]+(j>1?c(j-2)*E[j-2]:A(0)))/a(j);
   W=W+C[j]*pow(R,j);D=D+j*C[j]*pow(R,j-1);if(j>1)U=U+j*(j-1)*C[j]*pow(R,j-2);
   F=F+E[j]*pow(R,j);G=G+j*E[j]*pow(R,j-1);
 }
 A k=(b(5)+R*c(5))*C[5]+c(4)*C[4],l=db(5)*C[5]+(b(5)+R*c(5))*E[5]+c(4)*E[4];
 A Y=k/93,T=(q(47,1000)*Y+pow(R,3)*l)/84;
 auto show=[](const char*n,A x){printf("%s ",n);up(x).print(13);puts("");};
 show("K0",k);show("K1",l);show("Y",Y);show("T",T);show("W",W+Y*pow(R,5)/5);show("W1",D+Y*pow(R,4));show("poly2",U);show("diff",F+T*sq(R)/2);show("diff1",G+T*R);
}
