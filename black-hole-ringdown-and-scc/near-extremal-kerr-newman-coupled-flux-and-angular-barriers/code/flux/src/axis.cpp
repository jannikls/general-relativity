#include "coupr_head.inc"
int main(){
  for(R q:{.999L,.998L,.99L}){
    R d=std::sqrt(1-q*q),rm=1-d,km=d/(rm*rm);
    for(int nx:{8,14}){
      std::vector<R> x,h;
      gl(nx,x,h);
      R total=0;
      for(int l=1;l<=6;l++){
        R sum=0;
        for(int i=0;i<16;i++)for(int j=0;j<nx;j++){
          R w=km*(i+(.5L+.5L*x[j]))/2;
          Sys<C> sol(0,q,0,w,l,l,60);
          C e,g,b;sol.flux(e,g,b,-1,999);
          sum+=h[j]*e.real()*(2*l+1)*km/4;
        }
        total+=sum;
        printf("q=%.3Lf n=%d L=%d delta=%.11Le C=%.11Le\n",q,nx,l,sum/(4*PI*PI*rm*rm*km*km),total/(4*PI*PI*rm*rm*km*km));
      }
      fflush(stdout);
    }
  }
}
