// farm.cpp restricted to rho = p/sqrt(M) < I1/40 (translated far chart: p<=.048, rho<=.0159)
#include "ctr.hpp"
// variant of farx.cpp with the threshold M0 as an argument
// smallest EFFECTIVE contour rate = rate + pi*min|tau|  (|D|<=(|t|+1/(2pi)) exp(-rate_eff M)) over the spectrally admissible (rho,tau) for M>=59 (m<=1/59), kappa in [0,1/100], best of several heights in [1/2,3/2]
int main(int argc,char**argv){
 init(argc,argv);struct C{int i,j;};vector<C> c;const int M0=atoi(argv[3]);
 const int I1=atoi(argv[4]);for(int i=0;i<I1;i++)for(int j=0;j<88;j++){A Q0=sq(q(i,40))/4-q(j-43,100)-q(1,1000000),r=q(i+1,40);
  if(0<Q0&&r+8*sq(r)/(M0*M0*Q0)<sq(Q0))continue;c.push_back({i,j});}
 vector<A> best(c.size());vector<int> hb(c.size());const A kap=hull(0,q(1,100)),m=hull(0,q(1,M0));
 parallel(c.size(),[&](int id){A rho=slab(c[id].i,40),t=slab(c[id].j-44,100);best[id]=-1000;
  int k0=min(142,max(52,66+c[id].i*7/10+(c[id].j-44)/4));
  for(int k:{k0,k0+15,k0+30,k0-12}){if(k<50||k>150)continue;A h=q(k,100),o=0;for(int s=0;s<480;s++)o=o+dens(rho,t,m,h,kap,slab(s,120));{int j=c[id].j-44;o=low(o/120+pi()*t+pi()*q(j>=0?j:-(j+1),100));}if(best[id]<o){best[id]=o;hb[id]=k;}
   }
 });
 A mn=1000;int w=0,neg=0;for(size_t i=0;i<c.size();i++){if(!(q(3,10)<best[i]))neg++;if(best[i]<mn){mn=best[i];w=i;}}
 printf("admissible boxes %zu of 11616, minimum rate ",c.size());mn.print(8);printf(" at rho %d tau %d H %d ; boxes below .3: %d\n",c[w].i,c[w].j-44,hb[w],neg);
 for(size_t i=0;i<c.size();i++){A l=low(best[i]);printf("R %d %d %d %.6f\n",M0,c[i].i,c[i].j-44,arf_get_d(arb_midref(l.a),ARF_RND_DOWN)-2e-6);}
}
