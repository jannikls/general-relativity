#pragma once
#include "angpoly.hpp"
// Outgoing solutions at midpoint, with the common (d/2)^s omitted.
Vec wave(B d,B w,B Q,B t,int side){
 B J=side==1?4*w+t:-t,rw=(1+side*d)*w,sw=-side*d*w;
 B s=sp(),q=B(31)/32;
 int N=side==1?146+int(2.6*bound(w).guess()):166+int(5.7*bound(w).guess());
 for(;;N+=24){
  require(N<20000);
  B v=B(1)/(N+1),U=1+(spin2-1)*v+bound(s*(s-1)-Q)*sqr(v),V=(4+(2*spin2-2)*v)*bound(rw);
  B ratio=sqrt(large(sqr(U),(sqr(U)+sqr(V*v))/(1+sqr(v*J))))/2;
  if(ratio+bound(sw)*(1+(spin2-1)*v)*v/q<q)break;
 }
 C cur(1),lag,sum(1),ds,b,c,den,aux,tmp;
 acb_set_arb_arb(den.x,B(0).x,J.x);
 B R=s*(s-1)-Q;
 for(int n=1;n<=N;n++){
  arb_add_ui(acb_realref(b.x),R.x,n*(n+spin2-1),bits);
  arb_mul_ui(acb_imagref(b.x),rw.x,4*n+2*spin2-2,bits);
  arb_mul_ui(acb_imagref(c.x),sw.x,2*n+2*spin2-2,bits);
  arb_add_ui(acb_realref(den.x),s.x,n,bits);
  acb_mul(tmp.x,b.x,cur.x,bits);
  acb_addmul(tmp.x,c.x,lag.x,bits);
  acb_mul_ui(aux.x,den.x,2*n,bits);
  acb_div(lag.x,tmp.x,aux.x,bits);
  acb_swap(cur.x,lag.x);
  acb_add(sum.x,sum.x,cur.x,bits);
  acb_addmul_ui(ds.x,cur.x,n,bits);
 }
 B M=large(bound(cur),q*bound(lag));
 C y=inflate(sum,31*M),ld(0,J-2*w+sw);
 return {y,-side*(inflate(ds,31*(N+32)*M)+ld*y)};
}
B mix(B w,B d,B c,B Q,B m,B t){
 B L=4*w+t;
 B W=norm(wedge(wave(d,w,Q,t,1),wave(d,w,Q,t,-1)));
 if(spin2==1)return W*(Q+B(1)/4)/(4*(1+4*sqr(L))*(B(1)/4+sqr(t)));
 return W*(sqr(Q)+4*m*c-4*sqr(c))/(64*t*L*(1+sqr(L))*(1+sqr(t)));
}
B scaledTrace(Fit&f,B z,B t){
 B m=f.m;Kerr k(z);
 B w=freq(z,t,m)/2,c=k.a*w,E=f.approx(c);
 B Q=E+sqr(c)-2*m*c,X=PI()*(4*w+t),Y=PI()*t;
 B N=mix(w,k.d,c,Q,m,t);
 B v=spin2==1?(1+exp(-2*X))*(1+exp(2*Y))*N:-expm1(-2*X)*expm1(2*Y)*N;
 v=v-1-exp(-8*PI()*w);
 require(arb_is_finite(v.x));return v;
}
