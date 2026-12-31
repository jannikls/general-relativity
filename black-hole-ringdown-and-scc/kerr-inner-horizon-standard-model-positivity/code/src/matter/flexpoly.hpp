#pragma once
#include "flexang.hpp"
B costurn(B a){ B t;arb_cos_pi(t.x,a.x,bits);return t;}
struct Grid{
 int n; BS co;
 Grid(int n):n(n),co(4*n){
  for(int j=0;j<4*n;j++)co[j]=costurn(B(j)/(2*n));
 }
 B node(int i){return co[2*i+1];}
 BS trans(const BS&v){
  BS u(n);require(int(v.size())==n);
  for(int i=0;i<n;i++){
   for(int j=0;j<n;j++)arb_addmul(u[i].x,v[j].x,co[((2*j+1)*i)%(4*n)].x,bits);
   u[i]=u[i]*(i?2:1)/n;
  }
  return u;
 }
};
B val(const BS&a,B x){
 B b,c;
 for(int i=int(a.size())-1;i>0;i--){B r=a[i]+2*x*b-c;c=b;b=r;}
 return a[0]+x*b-c;
}
B l1(const BS&a){B v;for(auto&r:a)v=v+bound(r);return upper(v);}
B deriv(const BS&a){B v;for(int i=1;i<int(a.size());i++)v=v+i*i*bound(a[i]);return upper(v);}
B chrom(B z,B t,B m){return (1-1/(1+sqr(z)))*m+z*(B(1)/2-1/(1+sqr(z)))*t;}
B freq(B z,B t,B m){return m*z+(sqr(z)-1)*t/2;}
struct Fit{
 B m,l;int N,ix; B c0,rc,res,eps,gap;
 BS E;
 vector<BS> V;
 Fit(int M,int L,B z0,B z1,B t0,B t1,int n):m(half(M)),l(half(L)),ix((L-max(spin2,abs(M)))/2){
  B cb=chrom(hull(z0,z1),hull(t0,t1),m);
  c0=center(cb);rc=radius(cb);
  N=ix+48+int(bound(cb).guess()*.82);
  Grid p(n);
  BS en(n);vector<BS> v(N,BS(n));
  for(int j=0;j<n;j++){
   auto pt=angular(M,L,c0+rc*p.node(j),false,N-(ix+32));
   en[j]=center(pt.E);
   require(pt.v.size()==size_t(N));
   B sign=pt.v[ix]>0?1:-1;
   if(j){
    B test;for(int i=0;i<N;i++)test=test+pt.v[i]*v[i][j-1];
    sign=test>0?1:-1;
   }
   for(int i=0;i<N;i++)v[i][j]=center(pt.v[i])*sign;
  }
  E=p.trans(en);for(auto&f:E)f=center(f);
  for(auto&w:v){V.push_back(p.trans(w));for(auto&f:V.back())f=center(f);}
  // Residual and normalization defect are polynomials of degree <= 2n.
  Grid g(2*n+2);
  vector<BS> R(N+2,BS(g.n));BS normerr(g.n),a(N+4),b(N+4);
  B j0=half(max(spin2,abs(M)));
  for(int i=0;i<N+4;i++){B j=j0+i;
   a[i]=(-sp()*m)/(j*(j+1));if(i)b[i]=sqrt(B(j*j-sqr(sp()))*(j*j-m*m)/(B(j*j)*(4*j*j-1)));}
  auto apply=[&](BS u){
   BS w(N+4);for(int i=0;i<N+3;i++)w[i]=a[i]*u[i]+(i?b[i]*u[i-1]:B())+b[i+1]*u[i+1];
   return w;
  };
  for(int j=0;j<g.n;j++){
   B x=g.node(j),c=c0+rc*x,e=val(E,x);
   BS u(N+4);B rr=-1;
   for(int i=0;i<N;i++){u[i]=val(V[i],x);rr=rr+sqr(u[i]);}
   BS w=apply(u),t=apply(w);
   for(int i=0;i<N+2;i++)R[i][j]=((j0+i)*(j0+i+1)-e)*u[i]+spin2*c*w[i]-sqr(c)*t[i];
   normerr[j]=rr;
  }
  B delta=l1(g.trans(normerr));require(delta<B(1)/10);
  B r2;for(auto&q:R)r2=r2+sqr(l1(g.trans(q)));
  res=upper(sqrt(r2/(1-delta)));
  gap=B(l)/10;
  require(res<gap/4);
  int div=1+int(4.3*(rc*(spin2+2*bound(cb))+deriv(E)).guess()/l.guess());
  for(int j=0;j<div;j++){
   B x=B(2*j+1-div)/div;
   auto pt=angular(M,L,c0+rc*x,false,N-(ix+32));
   B cost=(rc*(spin2+2*bound(cb))+deriv(E))/div+bound(pt.E-val(E,x));
   require(cost+gap<pt.gap);
  }
  eps=upper((1+sqr(bound(cb))+spin2*bound(cb)+l1(E))*(2*res/gap+2*delta)+3*res);
 }
 B approx(B c){return val(E,(c-c0)/rc);}
 // Real interval of angular parameter. Bound motion from the central vector.
 BS trial(B c){
  B y=(c-c0)/rc,x=center(y);
  require(bound(x)<1);BS u;
  for(auto&v:V)u.push_back(inflate(val(v,x),radius(y)*deriv(v)));
  return u;
 }
};
