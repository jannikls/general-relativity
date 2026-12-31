#pragma once
#include "ball.hpp"
inline A q(int n,int d=1){return A(n)/d;}
inline A low(const A&x){return -up(-x);}
inline A mid(const A&x){A y;arb_get_mid_arb(y.a,x.a);return y;}
inline A radius(const A&x){A y;arb_get_rad_arb(y.a,x.a);return y;}
inline A therm(const A&t){
 A a=pi()*t;
 if(arb_contains_zero(t.a))return err(1/(2*pi()),ab(t));
 return t/(2*sinh(a));
}
inline A amplitude(const A&b,const A&t,const A&p,int R){
 const int M=R*R; int N=M; while(N>16 && M-N<R*p*7/10) --N; Z z=Z(R,R)/sqrt(A(2)),c=I*z*p,d=z*b,it=I*t;
 Z hm=0,u=1,H=1,Hd=3,B=d+c*q(5,2),tmp,term;
 for(int k=1;k<=N;k++){
  acb_sub(B.a,B.a,c.a,prec);
  acb_mul(term.a,B.a,u.a,prec);
  acb_add_si(tmp.a,it.a,3-k,prec);
  acb_mul_si(tmp.a,tmp.a,5-k,prec);
  acb_addmul(term.a,tmp.a,hm.a,prec);
  acb_div_si(term.a,term.a,-k*M,prec);
  acb_add(H.a,H.a,term.a,prec);acb_addmul_si(Hd.a,term.a,3-k,prec);
  acb_swap(hm.a,u.a);acb_swap(u.a,term.a);
 }
 A res=ab((B-c)*u+(4-N)*(2-N+it)*hm)+ab((3-N)*(1-N+it)*u);
 A G=(ab(d+c*q(3,2))+ab(3*(1+it)))/(N+1);
 A den=M-G;check(0<den,"slow series");
 A eh=up(res/den);H=err(H,eh/(N+1));Hd=err(Hd,eh*(1+q(3,N+1)));
 Z f=1,fm=0,F=1,Fd=2-it,div;
 B=d+c*(q(-1,2)-it);
 int J=2*M+14*R;
 while(!(2*(ab(d)+ab(c)*(J+3+ab(t))+M*(J+3+ab(t)))<sq(A(J))))J+=R;
 for(int k=1;k<=J;k++){
  acb_add(B.a,B.a,c.a,prec);
  acb_sub_ui(tmp.a,it.a,0,prec);
  acb_neg(tmp.a,tmp.a); acb_add_si(tmp.a,tmp.a,k-3,prec);
  acb_mul(term.a,tmp.a,fm.a,prec);
  acb_mul_si(term.a,term.a,M,prec);
  acb_submul(term.a,B.a,f.a,prec);
  acb_add_ui(div.a,tmp.a,5,prec);acb_mul_ui(div.a,div.a,k,prec);
  acb_div(term.a,term.a,div.a,prec);
  acb_add(F.a,F.a,term.a,prec); acb_add_ui(tmp.a,tmp.a,5,prec);acb_addmul(Fd.a,term.a,tmp.a,prec);
  acb_swap(fm.a,f.a);acb_swap(f.a,term.a);
 }
 A er=hi(ab(fm),ab(f));
 F=err(F,2*er);Fd=err(Fd,(2*J+14+2*ab(t))*er);
 return exp(-M-R*p*sqrt(A(2)))*pow(A(R),6)*sq(ab(H*Fd-Hd*F))/(4+sq(t));
}
inline A valueD(A b,A t,A p,int R=10){
 return amplitude(b,t,p,R)/(1+sq(t))-exp(pi()*t)*therm(t);
}
inline A valueW(A b,A t,A p,int R=10){return valueD(b,t,p,R)/therm(t);}
