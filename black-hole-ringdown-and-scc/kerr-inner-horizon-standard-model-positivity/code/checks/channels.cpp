#ifdef GRAV
#define main upstream_main
#include "gain/gain.cpp"
#undef main
#else
#include "matter/range.hpp"
#endif
#include <flint/arb_hypgeom.h>
#include <iomanip>
int main(){
 bits=768;
#ifdef GRAV
 for(int j:{4}){
#else
 for(int j:{1,2}){spin2=j;
#endif
  for(int M:{j,j+2})for(int C10:{3,13}){
   B c=B(C10)/10;
#ifdef GRAV
   int arg=M/2;
   Eigen eig=angular(2,arg,arg,c,true);
#else
   int arg=M;
   Eigen eig=angular(M,M,c,true);
#endif
   int N=eig.v.size();
   auto sqamp=[&](B x){
     auto v=basis(arg,N,x);B q;
     for(int k=0;k<N;k++)q=q+v[k]*eig.v[k];
     return sqr(q);
   };
   // Squared finite Jacobi expansion has degree <= 2(N-1)+M.
   require(2*N-2+M<192);
   B norm,pair;
   for(int k=0;k<96;k++){
    B x,w;arb_hypgeom_legendre_p_ui_root(x.x,w.x,96,k,bits);
    B y=(1+x)/2;
    norm=norm+w*sqamp(x);
    pair=pair+w*(sqamp(y)+sqamp(-y))/2;
   }
   require(has0(norm-1)&&has0(pair-1)&&radius(norm)<decimal("1e-45")&&radius(pair)<decimal("1e-45"));
   cout<<"norm "<<j<<" "<<M<<" "<<C10<<" "<<norm.str(6)<<" hemisphere "<<pair.str(6)<<endl;
   for(int k:{-8,-3,0,3,8})
    cout<<"POINT "<<j<<" "<<M<<" "<<C10<<" "<<k<<" "<<setprecision(17)<<sqamp(B(k)/8).guess()<<endl;
  }
 }
}
