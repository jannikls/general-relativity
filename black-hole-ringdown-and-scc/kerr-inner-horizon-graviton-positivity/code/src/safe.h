#pragma once
#include "jobs.hpp"
// Outgoing common gauge. Use a first difference in the outer recurrence.
Vec jet8(B d,B w,B t,B Q,bool outer,B x){
 B z=outer?1-x:x;
 B R=outer?1+d:1-d,S=outer?4*w+t:-t;
 B W=4*d*w;
 C U(1),T,h(1),j(outer?1:0);
 B s=B(1)/2;
 B f=z*w*R,g=z*z*W,p=z*(2-Q);
 int N=outer?(x<B(1)/8?410:x<B(5)/32?320:x<B(3)/16?280:x<B(1)/4?238:198):int(95+bound(w).guess()*x.guess()*3.55);
 for(;;N+=32){
  B n=N+1;
  if(outer){
   B den=sqrt(sqr(n+2)+sqr(S));
   B b=(bound(2-Q)/n+1+bound(6*(1-d)*w)/n+bound(t))/den;
   B c=bound(W)*(1+3/n)/den;
   s=x*B(4)/5;
   if(b+c*s<s&&z*(1+s)<1)break;
  }else if(z*(1+3/n+bound(2-Q)/sqr(n)+(4+6/n)*bound(R*w)/n)+bound(g)*(1+3/n)/(n*B(4)/5)<B(4)/5)break;
  require(N<20000);
 }
 C den,coef,temp,next;
 B c0dummy,c0=6*z*(1-d)*w,ct=z*t,cv=outer?z*W:g;
 for(int n=1;n<=N;n++){
  arb_set_si(acb_realref(den.x),n*(n+2));
  arb_mul_ui(acb_imagref(den.x),S.x,n,bits);
  arb_set(acb_realref(coef.x),p.x);
  arb_addmul_ui(acb_realref(coef.x),z.x,outer?n:n*(n+3),bits);
  if(outer){
   arb_set(acb_imagref(coef.x),c0.x);
   arb_submul_ui(acb_imagref(coef.x),ct.x,n,bits);
  }else arb_mul_ui(acb_imagref(coef.x),f.x,4*n+6,bits);
  acb_mul(temp.x,coef.x,h.x,bits);
  arb_mul_ui(c0dummy.x,cv.x,n+3,bits);
  arb_submul(acb_realref(temp.x),c0dummy.x,acb_imagref(j.x),bits);
  arb_addmul(acb_imagref(temp.x),c0dummy.x,acb_realref(j.x),bits);
  acb_div(next.x,temp.x,den.x,bits);
  if(outer){
   acb_swap(j.x,next.x);acb_mul_arb(h.x,h.x,z.x,bits);acb_add(h.x,h.x,j.x,bits);
  }else{acb_swap(h.x,j.x);acb_swap(h.x,next.x);}
  acb_add(U.x,U.x,h.x,bits);acb_addmul_ui(T.x,h.x,n,bits);
 }
 B q=outer?z*(1+s):B(4)/5;
 B M=large(bound(h),outer?bound(j)/s:q*bound(j)),tail=M*q/(1-q);
 return {inflate(U,tail),inflate(T,(N+1/(1-q))*tail)};
}
B rescaled(Kerr& k,int m,B w,B t,B E){
 B c=k.a*w,Q=E+sqr(c)-2*m*c,d=k.d,H=d*t,K=d*(4*w+t),D=4*sqr(d);
 B x=m>=700?B(3)/32:m>=515?B(7)/64:m>=390?B(1)/8:m>=310?B(5)/32:m>=90?B(3)/16:B(1)/4;
 Vec a=jet8(d,w,t,Q,true,x),b=jet8(d,w,t,Q,false,x);
 B F=star(2,m,k.a,d,w,Q);
 C W=powi(d,4)*2*sqr(x*(1-x))*(a[0]*b[1]*(1-x)+a[1]*b[0]*x);
 B I=norm(W)*sqr(D)*F/
   (2*k.r*(4*sqr(H)+D)*(4+sqr(H/d))*powi(d,4)/4*16*K*(D+sqr(K))*(D+4*sqr(K)));
 B X=PI()*(4*w+t),Y=PI()*t;
 B v=-expm1(-2*X)*expm1(2*Y)*I/(k.h*t)-1-exp(-8*PI()*w);
 require(arb_is_finite(v.x));return v;
}
