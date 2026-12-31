#pragma once
#include "bands.hpp"
B weight(int l,int m,B c){
 B n=2*l+1,v=c*c+4*c;
 B G=2*(sqr(n)+sqr(v))*(PI()/(2*n)+(sqrt(l*(l+1)+4*c+n+B(1)/4)+B(1)/2)/sqr(n));
 if(abs(m)>2)G=small(G,(l*(l+1)+v)/(abs(m)-2));
 return G;
}
B hull(B a,B b){B t;arb_union(t.x,a.x,b.x,bits);return t;}
B cosball(B t){B r;arb_cos(r.x,t.x,bits);return r;}
B sinball(B t){B r;arb_sin(r.x,t.x,bits);return r;}
// Return an upper bound on Gamma. Comparison starts at infinity.
// A common test at z >= 10 followed by lower step potentials.
B vertical(Kerr& k,int l,int m,B lo,B hi){
 B d=k.d,w=hull(lo,hi),a=k.a,c=a*hi;
 B E=l*(l+1)-4*c-sqr(c),sigma=(2*w-a*m)/d;
 B X=PI()*(2*k.t*hi-m*a)/d;
 if(!(lo>0&&hi*d<10))return 1;
 B L=log(22/(d*hi)),z=w*d*exp(L)/2;
 if(!(z>9))return 1;
 B R=1/cosh(L);
 B low=E+B(1)/4-8*sqr(hi)-B(15)/4*sqr(R)-2*hi*d*exp(-L)-4*bound(sigma)*R;
 if(!(low> -3))return 1;
 int N=180;
 B step=L/N,V[2],P[2];
 for(int j=0;j<2;j++){
  int s=j?2:-2;
  // use the lower endpoint of v(z) and of its inward slope ratio
  V[j]=lower(exp(-z-6/z-(s+B(1)/2)*log(z)));
  P[j]=V[j]*lower(z+s+B(1)/2-6/z);
 }
 // If the initial value is replaced by a smaller one, the initial
 // logarithmic derivative, not just the derivative, must be bounded.
 if(!(V[0]>0&&V[1]>0))return 1;
 B r=exp(step),y=exp(L);
 for(int i=0;i<N;i++){
  B e=hull(y/r,y);y=y/r;
  B Cc=(e+1/e)/2,Sh=(e-1/e)/2,H=(sqr(e)-1)/(sqr(e)+1);
  B u=E+B(1)/4+sqr(w)*(sqr(a)-4-4*sqr(H)+sqr(d*Cc))+(sqr(sigma)-B(15)/4)/sqr(Cc);
  B v=4*(w*d*Sh+sigma*H/Cc);
  for(int j=0;j<2;j++){
   B U=lower(j?u+v:u-v);
   B x=sqrt(absolute(U)),b=x*step;
   B co,si;
   if(U>0){co=cosh(b);si=sinh(b)/x;}
   else if(U<0){if(!(b<2))return 1;co=cosball(b);si=sinball(b)/x;}
   else{co=1;si=step;}
   B f=V[j],p=P[j];
   V[j]=co*f+si*p;P[j]=U*si*f+co*p;
   if(!(V[j]>0))return 1;
  }
 }
 B M=exp(PI()*sigma)*(P[0]*V[1]+P[1]*V[0])/2;
 if(!(M>1))return 1;
 return upper(small(B(1),expm1(2*X)/(exp(2*X)+lower(M))));
}
