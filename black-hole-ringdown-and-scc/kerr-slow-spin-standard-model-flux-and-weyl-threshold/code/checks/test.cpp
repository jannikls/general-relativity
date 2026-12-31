#include "base.hpp"
static A dd(double x){A r;arb_set_d(r.a,x);return r;}
int main(int argc,char**argv){
 prec=256;nt=1;
 vector<array<double,3>> pts={{1.3,.4,2.1},{-.5,-.7,1.2},{6,1.1,5},{.2,.05,.3}};
 for(auto v:pts){
  A b=dd(v[0]),t=dd(v[1]),p=dd(v[2]);
  printf("J %d b %g t %g p %g D ",JJ,v[0],v[1],v[2]);valueD(b,t,p,12).print(18);
  printf(" amp ");amplitude(b,t,p,12).print(18);puts("");
 }
}
