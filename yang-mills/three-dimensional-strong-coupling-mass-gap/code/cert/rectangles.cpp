#include "arb_core.hpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <cmath>
#include <flint/arb_hypgeom.h>
#include <iostream>
using namespace grproof;
using namespace std;
Arb loga(Arb a){Arb b;arb_log(b.v,a.v,precision);return b;}
Arb expa(Arb a){Arb b;arb_exp(b.v,a.v,precision);return b;}
Arb I(int n, Arb x){Arb z,j(n);arb_hypgeom_bessel_i(z.v,j.v,x.v,precision);return z;}
Arb Z(Arb t){return 2*I(1,t)/t;}
constexpr int N=200;
Arb coeff[5][N+1];
void init(){
 coeff[1][0]=1;
 for(int i=1;i<=N;i++)coeff[1][i]=coeff[1][i-1]/(i*(i+1));
 for(int d=2;d<=4;d++)for(int i=0;i<=N;i++)for(int j=0;j<=i;j++)
    coeff[d][i]=coeff[d][i]+coeff[d-1][i-j]*coeff[1][j];
}
// R is the squared length of a sum of d independent uniform unit quaternions.
// Return log E[Z(b sqrt R)^p] / p. The omitted exponential majorant
// starts with order 2N+2 and has argument bounded by b*d*p.
Arb upperStar(int d,int p,Arb b){
 Arb t=b*d*p,rem=1,s=0;
 for(int i=1;i<=2*N+2;i++)rem=rem*t/i;
 rem=rem/(1-t/(2*N+3));
 for(int i=N;i>=0;i--)s=s*(b*b/4)+coeff[d][i]*coeff[p][i]/coeff[1][i];
 return loga(inflate(s,rem))/p;
}
Arb lowerStar(int d,Arb b){
 Arb r=Arb(3*d-1)/2;
 return d*loga(Z(b*sqrt(r)))/r;
}
void solve(int w,int twice){
 int F=w*2,E=5*w+2,k=(twice+1)/2;
 Arb b=Arb(twice)/2;
 // Eliminate the even sublattice. On 3x3 sites the opposite degree is 3.
 Arb U,L;
 int p=w==2?3:4;
 for(int j=0;j<=2;j++)for(int i=0;i<=w;i++)if((i+j)%2==0){
    int d=2+int(j==1)+int(i>0&&i<w);
    U=U+upperStar(d,p,b);L=L+lowerStar(d,b);
 }
 Arb z=Z(b),u=I(2,b)/I(1,b),v=I(3,b)/I(1,b);
 Arb h=expa(U-E*loga(z)),R=expa(U-L),rho=(R-1)/(R+1);
 Arb sigma2=1+3*v-4*u*u;
 Arb lowerStep=sigma2/(R*h*(1/power(u,4)+4*u*u));
 Arb t=power(rho,k),a=power(lowerStep,k);
 require(h>1&&t<1&&a>0&&t>a,"two-sided");
 Arb q=(F+1)*t/2;
 if(twice<=2||(w==2&&twice<=3))require(q<1,"row test");
 cout<<"rectangle "<<w<<" 2 "<<twice<<" "<<k;
 for(auto& x:vector<Arb>{U,L,h,R,lowerStep,rho,a,t,t*t,q})
    cout<<" "<<x.canonical(30);
 cout<<endl;
}
int main(int argc,char** argv){
 require(argc==2,"bits");Precision bits(stoi(argv[1]));flint_set_num_threads(1);
 init();
 for(int w:{2,3})for(int b:{2,3,4,6,8})solve(w,b);
 cout<<"rectangles OK"<<endl;
}
