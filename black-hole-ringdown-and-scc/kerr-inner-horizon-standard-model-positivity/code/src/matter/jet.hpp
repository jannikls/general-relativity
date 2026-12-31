#include "flexorder.hpp"
Vec jet(B d,B w,B t,B Q,bool outer,B x){
 B z=outer?1-x:x;
 B R=outer?1+d:1-d,S=outer?4*w+t:-t;
 B W=4*d*w,s=sp(),a=s*(s-1)-Q;
 C U(1),T,h(1),j(outer?1:0);
 B r=x*4/5;
 B f=z*w*R,g=z*z*W,p=z*a;
 int N=outer?int(54/x.guess()):int(121+3.4*x.guess()*bound(w).guess());
 for(;;N+=32){
  require(N<20000);B n=N+1;
  if(outer){
   B den=sqrt(sqr(n+s)+sqr(S));
   B b=(bound(a)/n+bound(s-1)+bound((2*spin2-2)*(1-d)*w)/n+bound(t))/den;
   B c=bound(W)*(1+(spin2-1)/n)/den;
   if(b+c*r<r&&z*(1+r)<1)break;
  }else if(z*(1+(spin2-1)/n+bound(a)/sqr(n)+(4+(2*spin2-2)/n)*bound(R*w)/n)+bound(g)*(1+(spin2-1)/n)/(n*B(4)/5)<B(4)/5)break;
 }
 C den,coef,temp,next;
 B tmp,c0=(2*spin2-2)*z*(1-d)*w,ct=z*t,cv=outer?z*W:g;
 for(int n=1;n<=N;n++){
  arb_set_si(acb_realref(den.x),n*(2*n+spin2));arb_mul_2exp_si(acb_realref(den.x),acb_realref(den.x),-1);
  arb_mul_ui(acb_imagref(den.x),S.x,n,bits);
  arb_set(acb_realref(coef.x),p.x);
  if(outer){
   if(spin2==1){arb_mul_ui(tmp.x,z.x,n,bits);arb_mul_2exp_si(tmp.x,tmp.x,-1);arb_sub(acb_realref(coef.x),p.x,tmp.x,bits);}
   arb_set(acb_imagref(coef.x),c0.x);
   arb_submul_ui(acb_imagref(coef.x),ct.x,n,bits);
  }else{
   arb_addmul_ui(acb_realref(coef.x),z.x,n*(n+spin2-1),bits);
   arb_mul_ui(acb_imagref(coef.x),f.x,4*n+2*spin2-2,bits);
  }
  acb_mul(temp.x,coef.x,h.x,bits);
  arb_mul_ui(tmp.x,cv.x,n+spin2-1,bits);
  arb_submul(acb_realref(temp.x),tmp.x,acb_imagref(j.x),bits);
  arb_addmul(acb_imagref(temp.x),tmp.x,acb_realref(j.x),bits);
  acb_div(next.x,temp.x,den.x,bits);
  if(outer){
   acb_swap(j.x,next.x);acb_mul_arb(h.x,h.x,z.x,bits);acb_add(h.x,h.x,j.x,bits);
  }else{acb_swap(h.x,j.x);acb_swap(h.x,next.x);}
  acb_add(U.x,U.x,h.x,bits);acb_addmul_ui(T.x,h.x,n,bits);
 }
 B q=outer?z*(1+r):B(4)/5;
 B M=large(bound(h),outer?bound(j)/r:q*bound(j)),tail=M*q/(1-q);
 return {inflate(U,tail),inflate(T,(N+1/(1-q))*tail)};
}
B mix(B w,B d,B c,B Q,B m,B t){
 B L=4*w+t,x=m<17?B(3)/8:m<45?B(1)/4:m<265?B(3)/16:m<365?B(5)/32:B(1)/8;
 Vec a=jet(d,w,t,Q,true,x),b=jet(d,w,t,Q,false,x);
 B W=4*powi(4*x*(1-x),spin2)*norm(a[0]*b[1]*(1-x)+a[1]*b[0]*x);
 if(spin2==1)return W*(Q+B(1)/4)/(4*(1+4*sqr(L))*(B(1)/4+sqr(t)));
 return W*(sqr(Q)+4*m*c-4*sqr(c))/(64*t*L*(1+sqr(L))*(1+sqr(t)));
}
B trace(Fit&f,B z,B t){
 B m=f.m;Kerr k(z);
 B w=freq(z,t,m)/2,c=k.a*w,E=f.approx(c);
 B Q=E+sqr(c)-2*m*c,X=PI()*(4*w+t),Y=PI()*t;
 B N=mix(w,k.d,c,Q,m,t);
 B v=spin2==1?(1+exp(-2*X))*(1+exp(2*Y))*N:-expm1(-2*X)*expm1(2*Y)*N;
 v=(v-1-exp(-8*PI()*w))*exp(-Y);
 require(arb_is_finite(v.x));return v;
}
