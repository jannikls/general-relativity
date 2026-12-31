#include "far.hpp"
int main(int argc,char**argv){
 init(argc,argv);
 check(1<784*pow(q(109,1000),3),"scale");
 vector<A> rate(132*88);
 parallel(132,[&](int i){
  for(int j=-44;j<44;j++){
   A rho=slab(i,40),t=slab(j,100),m=hull(0,q(109,1000));
   int k=min(142,66+i*7/10+j/4);
   A h=q(k,100);check(q(1,2)<h&&h<q(3,2),"height");
   A a=lam(rho,t,m,h,180);
   rate[i*88+j+44]=a;
  }
 });
 FILE *f=fopen(("rates"+to_string(prec)).c_str(),"w");check(f,"output");
 for(int i=0;i<132;i++){
   for(int j=0;j<88;j++){
    A x=rate[i*88+j]*10000;check(arb_is_finite(x.a),"rate");
    long r=arf_get_si(arb_midref(x.a),ARF_RND_FLOOR);A l=low(x);
    r=arf_get_si(arb_midref(l.a),ARF_RND_FLOOR);
    if(i%8==0&&j==44)printf("rho index %d tau index 0 lower %ld/10000\n",i,r);
    fprintf(f,"%ld\n",r);
   }
 }
 check(!ferror(f)&&!fclose(f),"file");
 puts("11616 contour boxes done");
}
