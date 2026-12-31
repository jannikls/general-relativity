// end-to-end pointwise test: certified lower integrand at random thin points, for comparison with an outside solver
#include "integrate.hpp"
#include <random>
static A dd(double x){A r;arb_set_d(r.a,x);return r;}
int main(int argc,char**argv){
 init(argc,argv);readall();int n=atoi(argv[3]);
 mt19937_64 g0(777+JJ);uniform_real_distribution<double> u(0,1);
 vector<array<double,3>> v(n);
 for(int i=0;i<n;i++){
  double xi,p,t=1.49*(2*u(g0)-1);
  if(i%2){xi=3.6*u(g0);p=.05+9*pow(u(g0),1.7)/(1+xi*xi*.5);}
  else{double ga=.05+.48*u(g0);xi=1/(ga*ga);p=(.15+3.2*u(g0))/xi;t=t*.8+.3;}
  v[i]={xi,p,t};
 }
 vector<array<double,5>> o(n);
 parallel(n,[&](int i){
  A xi=dd(v[i][0]),p=dd(v[i][1]),t=dd(v[i][2]),k=t-sq(p)/4,b=p*xi,g=sqrt(p),d=(sq(b)-k)/g;
  Part a=calc(p,t,b,g,d,k);o[i]={dbl(a.gain),dbl(a.loss),dbl(a.other),dbl(a.far),dbl(low(a.sum()))};});
 for(int i=0;i<n;i++)printf("pt %.17g %.17g %.17g %.10g %.10g %.10g %.10g %.10g\n",v[i][0],v[i][1],v[i][2],o[i][0],o[i][1],o[i][2],o[i][3],o[i][4]);
}
