#pragma once
#include "jobs.hpp"
struct Mat { Vec a,b; };
Vec applyM(const Mat& U,const Vec& v){return {U.a[0]*v[0]+U.b[0]*v[1],U.a[1]*v[0]+U.b[1]*v[1]};}
Mat product(const Mat& U,const Mat& V){return {applyM(U,V.a),applyM(U,V.b)};}
C stepPoint(int j,int n,B h,B d){
 B t=B(2*j)/n,x,y;
 arb_sin_cos_pi(y.x,x.x,t.x,bits);
 return C(1+d*cosh(h)*x,d*sinh(h)*y);
}
// Outgoing exponential and both outgoing indicial powers removed.
// For spin s the field transported here is exp(-i integral K/Delta) R_s.
Mat advance(C z,C e,B d,B a,B m,B s,B w,B Q,int degree){
 C i(0,1),iw=i*w,D=sqr(z-1)-sqr(d),P=2*(z-1);
 C A=(1+s)*P+2*i*((sqr(z)+sqr(a))*w-a*m),Ap=2*(1+s)+4*iw*z;
 C L=(2+4*s)*iw*z-Q+s*(s+1),Lp=(2+4*s)*iw;
 C f=-e/D,g=f*e,h=g*e;
 C a0=f*A,a1=f*P,b0=g*L,b1=g*Ap,b2=g,c0=h*Lp,c1=h*(2*iw);
 int N=degree;
 B q=B(4)/5;
 for(;;N+=32){
  B j=N-1;
  if(bound(a1)+bound(a0)/j+(bound(b2)+bound(b1)/j+bound(b0)/sqr(j))/q+(bound(c1)/j+bound(c0)/sqr(j))/sqr(q)<q)break;
  require(N<8000);
 }
 C past[2],prev[2]={C(1),C()},cur[2]={C(),e},sum[2]={C(1),e},der[2]={C(),e};
 for(int n=0;n<N-1;n++){
  C u=(n+1)*(a0+n*a1),v=b0+n*(b1+(n-1)*b2),t=c0+(n-1)*c1;
  for(int j=0;j<2;j++){
   C next=(u*cur[j]+v*prev[j]+t*past[j])/((n+1)*(n+2));
   past[j]=prev[j];prev[j]=cur[j];cur[j]=next;
   sum[j]=sum[j]+next;der[j]=der[j]+(n+2)*next;
  }
 }
 auto get=[&](int j)->Vec{
  B T=large(bound(cur[j]),large(q*bound(prev[j]),sqr(q)*bound(past[j])));
  return {inflate(sum[j],4*T),inflate(der[j],(4*N+20)*T)/e};
 };
 return {get(0),get(1)};
}
