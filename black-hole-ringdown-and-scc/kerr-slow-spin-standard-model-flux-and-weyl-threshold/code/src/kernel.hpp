#pragma once
// D_s for s=JJ/2, JJ in {1,2,4}. Generalizes the spin-two evaluator of earlier draft (same series, same remainder argument).
#include "ball.hpp"
#ifndef JJ
#error JJ
#endif
constexpr bool FERMI=JJ%2;
constexpr int MM=JJ-1;               // S_s ~ z^MM at infinity
inline A q(int n,int d=1){return A(n)/d;}
inline A low(const A&x){return -up(-x);}
inline A mid(const A&x){A y;arb_get_mid_arb(y.a,x.a);return y;}
inline A radius(const A&x){A y;arb_get_rad_arb(y.a,x.a);return y;}
// even, decreasing positive prefactor: t/(2 sinh pi t) for bosons, 1/(2 cosh pi t) for fermions
inline A therm(const A&t){
 A a=pi()*t;
 if(FERMI)return 1/(2*cosh(a));
 if(arb_contains_zero(t.a))return err(1/(2*pi()),ab(t));
 return t/(2*sinh(a));
}
// |S_s(0)|^2 for the solution of zS''+(1-s+iK)S'+[beta-i m(z+p/2)]S=0, S~z^m, m=2s-1, K=t+pz+z^2
inline A amplitude(const A&b,const A&t,const A&p,int R){
 const int M=R*R; int N=M; while(N>16 && M-N<R*p*7/10) --N;
 const A s=q(JJ,2);
 Z z=Z(R,R)/sqrt(A(2)),c=I*z*p,d=z*b,smt=Z(s,-t),spt=Z(s,t);
 Z hm=0,u=1,H=1,Hd=MM,B=d+c*q(MM+2,2),tmp,term;
 for(int k=1;k<=N;k++){
  acb_sub(B.a,B.a,c.a,prec);
  acb_mul(term.a,B.a,u.a,prec);
  acb_neg(tmp.a,smt.a);acb_add_si(tmp.a,tmp.a,MM+2-k,prec);
  acb_mul_si(tmp.a,tmp.a,MM+2-k,prec);
  acb_addmul(term.a,tmp.a,hm.a,prec);
  acb_div_si(term.a,term.a,-k*M,prec);
  acb_add(H.a,H.a,term.a,prec);acb_addmul_si(Hd.a,term.a,MM-k,prec);
  acb_swap(hm.a,u.a);acb_swap(u.a,term.a);
 }
 A res=ab((B-c)*u+(MM+1-N)*((MM+1-N)-smt)*hm)+ab((MM-N)*((MM-N)-smt)*u);
 A G=(ab(d+c*q(MM,2))+ab(MM*(MM-smt)))/(N+1);
 A den=M-G;check(0<den,"slow series");
 A eh=up(res/den);H=err(H,eh/(N+1));Hd=err(Hd,eh*(1+q(MM,N+1)));
 Z f=1,fm=0,F=1,Fd=smt,div;
 B=d+c*(Z(q(-1,2))-I*t);
 int J=2*M+14*R;
 while(!(2*(ab(d)+ab(c)*(J+3+ab(t))+M*(J+3+ab(t)))<sq(A(J))))J+=R;
 for(int k=1;k<=J;k++){
  acb_add(B.a,B.a,c.a,prec);
  acb_neg(tmp.a,spt.a);acb_add_si(tmp.a,tmp.a,k-1,prec);
  acb_mul(term.a,tmp.a,fm.a,prec);
  acb_mul_si(term.a,term.a,M,prec);
  acb_submul(term.a,B.a,f.a,prec);
  acb_add_ui(tmp.a,smt.a,k,prec);
  acb_mul_ui(div.a,tmp.a,k,prec);
  acb_div(term.a,term.a,div.a,prec);
  acb_add(F.a,F.a,term.a,prec);acb_addmul(Fd.a,term.a,tmp.a,prec);
  acb_swap(fm.a,f.a);acb_swap(f.a,term.a);
 }
 A er=hi(ab(fm),ab(f));
 F=err(F,2*er);Fd=err(Fd,(2*J+14+2*ab(t))*er);
 return exp(-M-R*p*sqrt(A(2)))*pow(A(R),2*MM)*sq(ab(H*Fd-Hd*F))/(sq(s)+sq(t));
}
inline A valueD(A b,A t,A p,int R=10){
 A a=amplitude(b,t,p,R);
 if(JJ==1)return t*(exp(pi()*t)*therm(t)-a);
 if(JJ==2)return a-exp(pi()*t)*therm(t);
 return a/(1+sq(t))-exp(pi()*t)*therm(t);
}
inline A valueW(A b,A t,A p,int R=10){return valueD(b,t,p,R)/therm(t);}
