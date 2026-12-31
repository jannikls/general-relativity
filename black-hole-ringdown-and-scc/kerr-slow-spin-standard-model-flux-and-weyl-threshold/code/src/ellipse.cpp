#include "base.hpp"
#include "sector.inc"
int main(int argc,char**argv){
 init(argc,argv);
 A error=0;
 for(int k:{2,1,0}){
  A r=k==0?2:5,dr=(r+1/r)/2,di=(r-1/r)/2;
  int N=k==0?32:16;
  vector<A> bounds(N);
  parallel(N,[&](int i){
   A best=-100;
   for(int j=0;j<6;j++)for(int l=0;l<4;l++){
    A x=box(-1,1,i,N),y=hull(-1,1)*sqrt(hi(0,1-sq(x)));
    Z p=k==0?4+4*Z(x*dr,y*di):Z(box(0,8,j,6));
    Z b=k==1?4+10*Z(x*dr,y*di):Z(box(-6,14,k==0?j:l,k==0?6:4));
    Z t=k==2?Z(x*dr,y*di)*q(3,2):Z(box(q(-3,2),q(3,2),l,4));
    A d=k==0?hi(q(3,2),q(3,2)+(ab(p.im())-p.re())/sqrt(A(2))):q(5,2);
    int end=k==0?24:12;
    check(0<d+(p.re()-ab(p.im()))/sqrt(A(2)) && p.re()+ab(p.im())<end*sqrt(A(2)),"path");
    A m=bd(p,t,b,d,k==0?300:160,end);
    check(arb_is_finite(m.a),"finite");best=hi(best,m);
   }
   bounds[i]=best;
  });
  A best=-100;for(auto&r:bounds)best=hi(best,r);
  int n=k==0?P:k==1?B:T;
  error=error*sqrt(2*A(n))+4*exp(best)*pow(r,1-n)/(r-1);
  printf("axis %d order %d logW ",k,n);best.print(15);printf(" error ");error.print(10);puts("");fflush(stdout);
 }
 if(FERMI)error=4*error;            // the table stores t*w for fermions, |t|<=3.9 on the ellipse
 check(error<pow(A(10),-7),"ellipse bound");
}
