#include "angular.hpp"
// A secant of nu(c)+c^2 bounds the derivative from below by convexity.
B ground(const Angular&A,B x,B prev){
 B p=prev;
 for(int i=0;i<5;i++){
  J j=A.pivot(x,J(p,1));
  p=mid(p-j.a/j.b);
 }
 B e("1e-10");
 need(p>e&&A.pivot(x,p-e).a<0&&A.pivot(x,p+e,A.loss(x)).a>0,"bracket "+x.out());
 return wide(p,e);
}
int main(int argc,char**argv){
 try{
   bits=stoi(argv[1]);flint_set_num_threads(1);
   Angular A(12);
   B h=rat(1,1000),prev=ground(A,339*h,1),worst=1000;
   int arg=-1;
   cout<<"DRIFT_BAND "<<bits<<" 340 2416 1000"<<endl;
   for(int i=340;i<2416;i++){
     B l=i*h,r=(i+1)*h,v=ground(A,l,mid(prev));
     B dv=(v-prev)/h-3*h;
     need(dv>0,"lower derivative "+l.out());
     // On [l,r], nu>=v and 4d+3>=4(v-r^2)+3.
     B a=4*(v-sq(r))+3;
     B b=a*l*dv/2+sq(hull(l,r))*(2*v-11);
     need(a>0&&b>B("0.02"),"log coefficient "+l.out()+" "+b.out());
     B z;arb_get_lbound_arf(arb_midref(z.x),b.x,bits);
     if(z<worst){arg=i;worst=z;}
     if(i==340||i%100==0||i==2415)cout<<"CELL "<<i<<" "<<v.out(14)<<" "<<dv.out(12)<<" "<<z.out(10)<<endl;
     prev=v;
   }
   cout<<"DRIFT_MIN "<<arg<<" "<<worst.out(20)<<endl<<"DONE"<<endl;
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 flint_cleanup();return 0;
}
