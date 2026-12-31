// tests of the closed tables: random points against direct 256-bit kernel values; prints angular records for an outside eigen-solver
#include "integrate.hpp"
#include <random>
static A dd(double x){A r;arb_set_d(r.a,x);return r;}
int main(int argc,char**argv){
 init(argc,argv);readall();int n=atoi(argv[3]);
 mt19937_64 g(12345+JJ);uniform_real_distribution<double> u(0,1);
 vector<array<double,3>> v(2*n);for(auto&x:v)x={u(g),u(g),u(g)};
 atomic<int> bad{0},cnt{0},badf{0},cf{0},pos{0};mutex mu;double worst=1e9,wf=0;
 parallel(2*n,[&](int i){
  auto x=v[i];
  if(i<n){ // table and thermal cap: p<=8, |t|<1.5, beta in [-1,14]; the cap -h only applies on the spectrum, so compare the table alone
   double p=8*x[0]*x[0],t=3*x[1]-1.5,b=-1+15*x[2]*x[2];
   A P=dd(p),T=dd(t),B=dd(b);Kernel K(P,T);K.hot=A(1000000);
   A lo=K.band(B,B),D=valueD(B,T,P,p<3?12:16);cnt++;
   if(!(lo<up(D)))bad++;
   double r=dbl(D-lo);lock_guard<mutex> l(mu);worst=min(worst,r);
   if(0<lo)pos++;
  }else{
   double E=28+60*x[2]*x[2],p=9*x[0],t=5*x[1]-2.5;double k=t-p*p/4;
   if(k<0&&k*k/p-JJ*JJ*p/(2*fabs(k))+sqrt(2*fabs(k))>E)return;
   A P=dd(p),T=dd(t),B=dd(E/2);Kernel K(P,T);K.hot=A(1000000);
   int m=1;while(m<NM-1&&energy[m]<dd(E))m++;
   A f=K.far(m),D=valueD(B,T,P,20);cf++;
   if(!(low(ab(D))<f))badf++;
   double r=dbl(ab(D)/f);lock_guard<mutex> l(mu);wf=max(wf,r);
  }
 });
 printf("SPINx2 %d table points %d violations %d smallest slack %.3g positive bounds %d\n",JJ,(int)cnt,(int)bad,worst,(int)pos);
 printf("SPINx2 %d high-energy points %d violations %d largest |D|/bound %.4f\n",JJ,(int)cf,(int)badf,wf);
 for(int i:{3,250,420,555,640,701,770,799,800,950,1100,1299}){
  A a=acell(i);
  for(int m=0;m<ranks(i);m++){auto&L=angles[i].lev[m];
   printf("ang %d %d %d %.17g %.12g %.12g",JJ,i,m,dbl(mid(a)),dbl(dy(L.lo)),dbl(dy(L.hi)));
   for(int k:{40,120,170,199,200,230,280,360})printf(" %.10g %.10g",dbl(dy(L.L[k])),dbl(dy(L.U[k])));
   printf(" %.12g\n",dbl(dy(angles[i].next)));}
 }
}
