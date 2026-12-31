// Adapted from the angular enclosure. Return trial vector and graph norm error for both helicities.
#pragma once
#include "mesh.hpp"
struct Eigen {B E,pole,gap,err;vector<B> v;};
// Infinite pentadiagonal compression plus two spill rows. Binary64 guesses
// only select an inverse-iteration shift. Each index gets two inertia tests.
Eigen angular(int M,int L2,B c,bool deep=false,int extra=0){
 B s=sp(),m=half(M),l=half(L2),j0=large(s,absolute(m));int ix=(L2-max(spin2,abs(M)))/2,N=ix+(deep?70:32)+extra;
 using List=vector<B>;
 List x(N+3),y(N+3),a(N+2),b(N+2),g(N+2),p(N+2),v(N+2),u(N+2),z(N+2);
 for(int i=0;i<N+3;i++){
  B j=j0+i;
  if(j>0)x[i]=B(-m*s)/(j*(j+1));
  if(i)y[i]=sqrt(B(j*j-s*s)*(j*j-m*m)/(B(j*j)*(4*j*j-1)));
 }
 B cc=sqr(c),w=cc+2*s*bound(c);
 for(int i=0;i<N;i++){
  B j=j0+i;
  a[i]=j*(j+1)+2*s*c*x[i]-cc*(sqr(x[i])+sqr(y[i])+sqr(y[i+1]));
  b[i]=y[i+1]*(2*s*c-cc*(x[i]+x[i+1]));
  g[i]=-cc*y[i+1]*y[i+2];
 }
 auto factor=[&](B E,B cut){
  int neg=0;
  for(int i=0;i<N;i++){
   B d=a[i]-E-(i>=N-2?cut:B(0)),q=b[i];
   if(i>=2)d=d-sqr(g[i-2])/p[i-2];
   if(i){d=d-sqr(v[i-1])/p[i-1];q=q-v[i-1]*g[i-1]/p[i-1];}
   require(!has0(d)&&arb_is_finite(d.x));
   p[i]=d;v[i]=q;neg+=d<0;
  }
  return neg;
 };
 double L=-w.guess()-3,H=(l*(l+1)).guess()+w.guess()+3;
 vector<double> A(N),D(N),F(N);
 for(int i=0;i<N;i++){A[i]=a[i].guess();D[i]=b[i].guess();F[i]=g[i].guess();}
 for(int k=0;k<57;k++){
  double e=(L+H)/2,d1=1,d2=1,q=0;int neg=0;
  for(int i=0;i<N;i++){
   double d=A[i]-e-q*q/d1-(i>1?F[i-2]*F[i-2]/d2:0);
   q=D[i]-(i?q*F[i-1]/d1:0);d2=d1;d1=d;neg+=d<0;
  }
  (neg>ix?H:L)=e;
 }
 B shift;arb_set_d(shift.x,L+1e-10);
 factor(shift,0);
 for(int i=0;i<N;i++)u[i]=i%3+1;
 for(int k=0;k<(deep?8:5);k++){
  for(int i=0;i<N;i++){
   if(i)u[i]=u[i]-v[i-1]*u[i-1]/p[i-1];
   if(i>=2)u[i]=u[i]-g[i-2]*u[i-2]/p[i-2];
  }
  B sum;
  for(int i=N-1;i>=0;i--){
   u[i]=center((u[i]-v[i]*u[i+1]-g[i]*u[i+2])/p[i]);
   sum=sum+sqr(u[i]);
  }
  require(sum>0);
  B scale=1/sqrt(sum);
  for(int i=0;i<N;i++)u[i]=k==(deep?7:4)?u[i]*scale:center(u[i]*scale);
 }
 B E,P,res;
 for(int i=0;i<N+2;i++){
  z[i]=a[i]*u[i];
  if(i)z[i]=z[i]+b[i-1]*u[i-1];
  if(i>1)z[i]=z[i]+g[i-2]*u[i-2];
  if(i<N){
   z[i]=z[i]+b[i]*u[i+1]+g[i]*u[i+2];
   E=E+z[i]*u[i];
   if(!deep)P=P+(i%2?-1:1)*sqrt(B(2*(j0+i)+1)/2)*u[i];
  }
 }
 E=center(E);
 for(int i=0;i<N+2;i++)res=res+sqr(bound(z[i]-E*u[i]));
 B r=bound(sqrt(res)),gap=l*3/4;
 require(r<decimal(deep?"1e-45":"1e-14"));
 B tail=(j0+N)*(j0+N+1)-w-E-gap;
 require(tail>0);
 B cut=sqr(w)/tail;
 // At lower test get at least ix eigenvalues; at upper get at most ix+1.
 require(factor(E-gap,0)==ix);
 require(factor(E+gap,cut)==ix+1);
 u.resize(N); B ep=2*r/gap;
 return {inflate(E,r),sqr(inflate(P,(1+w+bound(E))*ep+2*r)),gap,(1+w+bound(E))*ep+2*r,u};
}
