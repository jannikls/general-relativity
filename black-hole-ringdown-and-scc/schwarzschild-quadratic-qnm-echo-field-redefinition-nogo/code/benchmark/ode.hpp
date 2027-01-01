// file: ode.hpp
// Taylor jets of separated solutions from (value, derivative) data
#pragma once
#include "num.hpp"
// Delta R''+(s+1)Delta' R'+[(K^2-2is(r-1)K)/Delta+4is w r-(E+a^2w^2-2amw)]R=0
inline void polyshift(const std::vector<Z>&p,const Z&r0,std::vector<Z>&q){ q=p; int n=p.size(); for(int i=0;i<n;i++)for(int j=n-2;j>=i;j--)q[j]+=r0*q[j+1]; }
inline std::vector<Z> pmul(const std::vector<Z>&a,const std::vector<Z>&b){std::vector<Z> c(a.size()+b.size()-1);for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]+=a[i]*b[j];return c;}
inline void taylor2(const std::vector<Z>&A,const std::vector<Z>&B,const std::vector<Z>&C,const Z&t0,Z y0,Z y1,int N,std::vector<Z>&y){ // A y''+B y'+C y=0
  std::vector<Z> a,b,c; polyshift(A,t0,a);polyshift(B,t0,b);polyshift(C,t0,c); y.assign(N+1,Z()); y[0]=y0;y[1]=y1; Z ia=Z(1)/a[0];
  for(int k=0;k+2<=N;k++){ Z s; for(int j=1;j<(int)a.size()&&j<=k;j++)s+=a[j]*y[k-j+2]*Z((k-j+2)*(k-j+1)); for(int j=0;j<(int)b.size()&&j<=k;j++)s+=b[j]*y[k-j+1]*Z(k-j+1); for(int j=0;j<(int)c.size()&&j<=k;j++)s+=c[j]*y[k-j]; y[k+2]=-(s*ia)/Z((k+2)*(k+1)); } }
inline J radjet(const Z&a,const Z&r0,const Har&h,const Z&E,int s,int N,const Z&R0,const Z&R1){ Z i=I_(),w=h.w; std::vector<Z> De={a*a,Z(-2),Z(1)},K={a*a*w-a*Z(h.m),Z(0),w}; auto A=pmul(De,De); auto B=pmul(De,{Z(-2*(s+1)),Z(2*(s+1))}); auto C=pmul(K,K); auto u=pmul({Z(1),Z(-1)},K); for(size_t j=0;j<u.size();j++)C[j]+=Z(2*s)*i*u[j]; auto v=pmul(De,{Z(0)-(E+a*a*w*w-Z(2*h.m)*a*w),Z(4*s)*i*w}); for(size_t j=0;j<v.size();j++)C[j]+=v[j];
  std::vector<Z> y; taylor2(A,B,C,r0,R0,R1,N,y); J f(N); f.nz=true; for(int k=0;k<=N;k++)f.c[ix(k,0)]=y[k]; return f; }
// (1-x^2)[(1-x^2)S']'+[(1-x^2)(c^2x^2-2csx+E+s^2+s... )-(m+sx)^2]S=0 ; here E is the s=-2 eigenvalue, E_s+s(s+1)=E+2
inline J angjet(const Z&a,const Z&x0,const Har&h,const Z&E,int s,int N,const Z&S0,const Z&S1){ Z c=a*h.w; std::vector<Z> q={Z(1),Z(0),Z(-1)}; auto A=pmul(q,q); auto B=pmul(q,{Z(0),Z(-2)}); Z m(h.m),S(s); std::vector<Z> C=pmul(q,{E+Z(2)-S*S,Z(-2*s)*c,c*c}); 
  // (1-x^2)*(E+2 - s^2 ...) : standard form ( c^2x^2 - (m+sx)^2/(1-x^2) - 2csx + s + A ), A+s(s+1)=E+2 -> s+A = E+2-s^2
  C[0]-=m*m; C[1]-=Z(2*s)*m; C[2]-=S*S; std::vector<Z> y; taylor2(A,B,C,x0,S0,S1,N,y); J f(N); f.nz=true; for(int k=0;k<=N;k++)f.c[ix(0,k)]=y[k]; return f; }
