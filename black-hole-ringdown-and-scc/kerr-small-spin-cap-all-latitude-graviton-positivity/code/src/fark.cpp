#include "ctr.hpp"
// region A: kappa in [0,1/100] as one ball, x in [0,4]; the tail x>=4 is handled by tail.cpp
int main(int argc,char**argv){
 init(argc,argv);
 vector<A> rate(132*88);const A kap=hull(0,q(1,100));
 parallel(132,[&](int i){
  for(int j=-44;j<44;j++){
   A rho=slab(i,40),t=slab(j,100),m=hull(0,q(109,1000));
   int k=min(142,66+i*7/10+j/4);A h=q(k,100),out=0;
   check(!(h<q(1,2))&&!(q(3,2)<h),"height");
   for(int s=0;s<720;s++)out=out+dens(rho,t,m,h,kap,slab(s,180));
   rate[i*88+j+44]=low(out/180+pi()*t);
  }
 });
 FILE*f=fopen(("ratesK"+to_string(prec)).c_str(),"w");check(f,"output");
 long mn=1<<30;int mi=0,mj=0;
 for(int i=0;i<132;i++)for(int j=0;j<88;j++){
   A l=low(rate[i*88+j]*10000);check(arb_is_finite(l.a),"rate");
   long r=arf_get_si(arb_midref(l.a),ARF_RND_FLOOR);
   if(r<mn){mn=r;mi=i;mj=j-44;}
   if(i%16==0&&j%11==0)printf("rho %d tau %d rate %ld\n",i,j-44,r);
   fprintf(f,"%ld\n",r);
 }
 check(!fclose(f),"file");
 printf("minimum rate %ld at rho %d tau %d ; 11616 boxes\n",mn,mi,mj);
}
