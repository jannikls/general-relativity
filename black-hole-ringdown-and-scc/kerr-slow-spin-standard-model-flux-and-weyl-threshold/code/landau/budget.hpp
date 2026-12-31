#pragma once
#include "ball.hpp"
const int boundLog[4]={32,139,63,207};
const int dim[][3]={{0,1000,0},{-90,1010,250},{-25,255,65},{-80,990,190}};
const int par[][3]={{-5,60,15},{-10,70,35},{-5,70,36},{0,1000,380}};
// Fill the entire ellipse, including its interior, by vertical strips.
// For the second variable use simple real dilation and a separate pole check.
inline void ellipse(int c){
 A r=A(33)/20,aa=(r+1/r)/4,bb=(r-1/r)/4;
 int n=2048;
 for(int k=0;k<n;k++){
   A z=hull(2*A(k)/n-1,2*A(k+1)/n-1);
   A v=up(bb*sqrt(hi(0,1-sq(z))));
   A x=A(1)/2+aa*z;
   if(c==2){x=x/4;v=v/4;}
   if(c==3){x=(1+3*x)/4;v=3*v/4;}
   A y=hull(-v,v);
   A tr=c? sq(x)-hull(0,sq(v)):x;
   A ti=c? 2*x*y:y;
   A fac=c<2?sq(A(235)/160):A(36);
   if(c){
    A lo=c==1?A(0):-A(18)/235;
    for(A r0:{lo,A(1)}){ A l=r0*235/(40*sqrt(A(40)));
      check(A(dim[c][0])/1000<l*x && l*x<A(dim[c][1])/1000,"B real");
      check(ab(l*y)<A(dim[c][2])/1000,"B imag");
    }
   }
   check(A(par[c][0])/1000<tr*fac/40 && tr*fac/40<A(par[c][1])/1000,"T real");
   check(ab(ti)*fac/40<A(par[c][2])/1000,"T imag");
   check(ab(Z(tr,ti))*fac<42,"t absolute");
   check(ab(Z(x,y))<2,"y absolute");
   // For t=r*(tr+i ti), r in [0,fac], require |Im t|<.48
   // whenever |Re t|<=.01.
   check(ab(ti)*fac<A(48)/100 || ab(ti)<48*ab(tr),"thermal strip");
 }
 printf("ellipse %d strips %d verified\n",c,n);
}
inline A expTail(int k,A r,int x){
 A sum=1;
 for(int j=1;j<=k;j++)sum=pow(A(x),j)+j*sum/r;
 return exp(-r*x)*sum/r;
}
constexpr int P=248, G=254, G0=172, G1=316;
inline void budget(){
 for(int c=0;c<4;c++)ellipse(c);
 check(38*38*38<235*235,"cutoff");
 A r=A(33)/20;
 A M=8000*pow(A(235),4)/sq(pi());
 auto charge=[&](int c,int d){return 4*M*exp(A(boundLog[c]))*pow(r,1-d)/(r-1);};
 A ig=charge(0,P),hiG=charge(1,2*G),loG=(charge(2,2*G0)+charge(3,2*G1))*pow(A(6)/235,4);
 A finite=330*loG+(ig+2*P*hiG)*2/(3*pow(A(159),3));
 A freq=(90*expTail(2,A(23)/10,36)+2*expTail(3,A(255)/100,40))/sq(pi());
 A lambda=expTail(5,A(193)/100,38)/(sq(pi())*pow(A(39),3));
 printf("interp ");ig.print();printf(" highGL ");hiG.print();printf(" lowGL ");loG.print();
 printf("\nall quadrature ");finite.print();printf(" frequency ");freq.print();
 printf(" lambda ");lambda.print();printf(" total ");(finite+freq+lambda).print();puts("");
 check(finite+freq+lambda<3/pow(A(10),30),"budget");
}
