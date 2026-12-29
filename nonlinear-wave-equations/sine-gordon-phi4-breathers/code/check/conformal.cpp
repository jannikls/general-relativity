// Real Chebyshev products and Borel continuation in a slit-plane coordinate.
// Only the two input force coefficients are needed. No stored residue enters.
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cassert>
using R=mpf_class;
using V=std::vector<R>;
int main(int argc,char**argv){
 assert(argc==5);
 int count=atoi(argv[1]), cut=atoi(argv[2]), law=atoi(argv[3]), bits=atoi(argv[4]);
 mpf_set_default_prec(bits);
 R b=law?1.5:1,c=law?-0.5:0.5;
 R A=sqrt(R(2)/(5*b*b/6+3*c/4)),k=sqrt(R(3));
 std::vector<V> u(count+4,V(cut+1)),v=u;
 u[1][1]=A;
 // v = b*u + c*u^2. The ODE forcing is u*v. Add both products in one pass.
 auto row=[&](int n){
   V force(cut+1),sq(cut+1);
   R scale, x;
   for(int t=1;t<n;t++){
    int r=n-t;
    for(int i=t%2;i<=std::min(t,cut);i+=2){
     scale=u[t][i]/2;
     for(int j=r%2;j<=std::min(r,cut);j+=2){
      int d=abs(i-j);
      x=scale*v[r][j];force[d]+=x;if(i+j<=cut)force[i+j]+=x;
      if(t<=r){
       x=scale*u[r][j]; if(t!=r)x*=2;
       sq[d]+=x;if(i+j<=cut)sq[i+j]+=x;
      }
     }
    }
   }
   for(int m=n%2;m<=cut;m+=2){
    if(m!=1)u[n][m]=(force[m]-(n-2)*(n-1)*u[n-2][m])/(1-m*m);
    v[n][m]=c*sq[m]+b*u[n][m];
   }
 };
 v[1][1]=b*A;
 row(2);
 std::cout<<std::setprecision(110)<<"initial "<<A<<" "<<u[2][0]<<" "<<u[2][2]<<std::endl;
 for(int n=3;n<count;n+=2){
   row(n);row(n+1);
   R forcing=0;
   // fundamental functional [cos1](cos_i cos_j) on adjacent degrees
   for(int i=1;i<=n+1;i++){
    auto &x=u[i],&y=v[n+2-i];
    forcing+=x[0]*y[1]+x[1]*y[0];
    for(int l=1;l<cut;l++)forcing+=(x[l]*y[l+1]+x[l+1]*y[l])/2;
   }
   R a=forcing/(n*(n+1)-6);
   // update only the coefficients that depend on the missing homogeneous solution
   u[n][1]=a;v[n][1]+=b*a;
   for(int j:{0,2}){
    R response=b*A*a/(1-j*j);
    u[n+1][j]+=response;v[n+1][j]+=b*response+c*A*a;
   }
 }
 // t=2w/(1-w^2), w=z/sqrt(3). Two real poles at z=+-1.
 // coefficient of z^(2m+1) formed by binomial expansion and Borel division.
 R fac=1,pow2=1,pow3=k;
 V coeff(count);
 for(int j=1;j<count;j++){
  fac*=j;pow2*=2;
  coeff[j]=pow2*u[j+1][2]/fac;
 }
 std::cout<<std::setprecision(145);
 for(int m=0;m<count/2;m++){
  R ans=0;
  mpz_class bin=1;
  for(int l=0;l<=m;l++){
    ans+=coeff[2*l+1]*bin;
    bin=bin*(m+l+1)*(m-l)/((2*l+2)*(2*l+1));
  }
  std::cout<<m<<" "<<-2*k*ans/pow3<<"\n";
  pow3*=3;
 }
}
