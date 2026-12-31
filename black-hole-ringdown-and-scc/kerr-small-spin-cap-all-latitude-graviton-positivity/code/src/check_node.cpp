#include "realnode.hpp"
int main(int argc,char**argv){
 init(argc,argv);int n=0;A radius0=0;
 for(int k:{0,1,7,185}) for(int jt:{-3,-1,0,1,3})for(int b=-6;b<=14;b++){
  A p=q(k,100000),t=q(jt,2);
  Z x=sample(p,t,b,0);
  A y=amplitude(b,t,p,10);
  check(arb_overlaps(sq(ab(x)).a,y.a),"node comparison");
  n++;radius0=hi(radius0,radius(ab(x)));
 }
 printf("zero deformation overlaps %d of 420 max radius ",n);radius0.print(9);puts("");
}
