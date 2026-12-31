// Independent RN axial master-wave audit. Natural units M=1. No interval claims.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using R=long double; using C=std::complex<R>;
const C I(0,1);const R pi=acosl(-1);
struct Pair{C f,u;};
struct Mode{
 R d,H,w,L,q;int N;
 Pair step(C r,C h,Pair y,bool start=false){
   C r2=r*r,r3=r*r2,r4=r2*r2,b=2.L*I*w;
   C U[]={r2*(r-1.L-d)*(r-1.L+d),4.L*r3-6.L*r2+2*H*r,6.L*r2-6.L*r+H,4.L*r-2.L,1};
   C V[]={2.L*r*(r-H)-b*r4,4.L*r-2*H-4.L*b*r3,2.L-6.L*b*r2,-4.L*b*r,-b};
   C W[]={q*r-L*r2-4*H,q-2*L*r,-L};
   C a[150]={};a[0]=y.f;a[1]=h*y.u;
   C hp[]={1,h,h*h,h*h*h,h*h*h*h,h*h*h*h*h};
   // coefficient of power n-2 at ordinary points, n-1 at regular singular points
   int s=start?1:0;
   for(int n=2-s;n<=N;++n){
     C acc=0;
     for(int j=0;j<=4;++j){
       int k=n+s-j;
       if(j>s && k>=2)acc+=U[j]*hp[j]*R(k*(k-1))*a[k];
       if(j+1>s && k>=2)acc+=V[j]*hp[j+1]*R(k-1)*a[k-1];
       if(j<=2 && k>=2)acc+=W[j]*hp[j+2]*a[k-2];
     }
     a[n]=-acc/(start?h*R(n)*(R(n-1)*U[1]+V[0]):R(n*(n-1))*U[0]);
   }
   C f=0,u=0;
   for(int n=N;n>=0;--n){f+=a[n];u+=R(n)*a[n];}
   return {f,u/h};
 }
 Pair inside(int sign){
   R r0=1+sign*d, h=-sign*std::min(d,r0)*0.25L;
   Pair y=step(r0,h,{1,0},true);
   R r=r0+h;
   while(fabsl(1-r)>1e-18L){
     R D=(r-1-d)*(r-1+d);
     R st=std::min({0.32L*(d-fabsl(r-1)),0.32L*r,2*fabsl(D)/(w*r*r),fabsl(1-r)});
     y=step(r,-sign*st,y);r-=sign*st;
   }
   return y;
 }
 R flux(R km){
   Pair left=inside(1),right=inside(-1);
   R beta=std::norm(d*d*(left.f*right.u-left.u*right.f)/(2*w));
   R rp=1+d, z=std::min(0.33L*d,1/w),stop=45/w;
   Pair Y=step(rp,I*z,{1,0},true);
   while(z<stop){
     R dz=std::min({0.34L*z,2*z*sqrtl(4*d*d+z*z)/(w*(rp*rp+z*z)),stop-z});
     Y=step(C(rp,z),I*dz,Y);z+=dz;
   }
   C r(rp,z),a=1,b=0,c=0,g=1;
   for(int n=0;n<28;++n){
     C t=((L-n*(n+1))*a+(2*(n*n-1)-q)*b/r+H*(4-(n-2)*(n+1))*c/(r*r))/(2.L*I*w*R(n+1)*r);
     c=b;b=a;a=t;g+=a;
   }
   R gamma=std::norm(g/Y.f);
   return w*gamma*(beta-1/expm1l(2*pi*w/km));
 }
};
int main(int argc,char **argv){
 if(argc<5)return 2;
 R Q=strtold(argv[1],nullptr),H=Q*Q,d=sqrtl(1-H),rm=1-d,km=d/(rm*rm);
 int maxl=atoi(argv[2]),n=atoi(argv[3]),N=atoi(argv[4]);
 if(N<20||N>140||n<2||n>64)return 2;
 std::vector<R> nodes,weights;
 for(int i=0;i<n;++i){
   R v=cosl(pi*(i+.75L)/(n+.5L)),der=0;
   for(int j=0;j<20;++j){
     R a=1,b=v;
     for(int k=2;k<=n;++k){R c=((2*k-1)*v*b-(k-1)*a)/k;a=b;b=c;}
     der=n*(v*b-a)/(v*v-1);R u=b/der;v-=u;
     if(fabsl(u)<1e-18L)break;
   }
   nodes.push_back(v);weights.push_back(2/((1-v*v)*der*der));
 }
 std::vector<R> grid={0,.025L,.07L,.14L,.23L,.4L,.65L,1,1.5L,2.4L,3.8L,6,9};
 R total=0;
 printf("Q=%Lg lmax=%d nodes=%d NT=%d",Q,maxl,n,N);
 for(int l=1;l<=maxl;++l){
   R L=l*(l+1),term=0;
   for(int s=-1;s<=(l==1?-1:1);s+=2){
     R q=3+s*sqrtl(9+4*H*(L-2));
     for(size_t h=1;h<grid.size();++h){
       R b=grid[h]*km,a=grid[h-1]*km;
       for(int j=0;j<n;++j){
         R w=((b+a)+(b-a)*nodes[j])/2;
         Mode m{d,H,w,L,q,N};
         term+=weights[j]*(b-a)/2*m.flux(km);
       }
     }
   }
   term*=R(2*l+1)/(4*pi*pi*rm*rm*km*km);
   total+=term;printf(" l%d=%.4Le",l,term);
 }
 printf(" C=%.10Le\n",total);
}
