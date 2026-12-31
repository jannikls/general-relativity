#pragma once
#include "ball.hpp"
inline A ratio(int a,int b=1){return A(a)/b;}
inline int twice;
inline A radial(A beta,A t,A p,int R){
 int J=twice,m=-J-1,M=R*R,N=M-int(R*p.val()*.7);
 A s=ratio(J,2),b0=ratio(J+1,2);
 Z v=Z(1,1)/sqrt(A(2)),br=R*v*beta,h=I*p,hr=h*v*R,it=I*t;
 Z hm=0,u=1,H=1,Hd=m,B=br-hr*(b0-1),tmp,term;
 for(int k=1;k<=N;k++){
  int e=m+2-k;
  acb_sub(B.a,B.a,hr.a,prec);
  acb_mul(term.a,B.a,u.a,prec);
  acb_add_si(tmp.a,it.a,e,prec);acb_add_arb(tmp.a,tmp.a,s.a,prec);
  acb_mul_si(tmp.a,tmp.a,e,prec);
  acb_addmul(term.a,tmp.a,hm.a,prec);
  acb_div_si(term.a,term.a,-k*M,prec);
  acb_add(H.a,H.a,term.a,prec);acb_addmul_si(Hd.a,term.a,m-k,prec);
  acb_swap(hm.a,u.a);acb_swap(u.a,term.a);
 }
 A res=ab((B-hr)*u+(m+1-N)*(m+1-N+s+it)*hm)+ab((m-N)*(m-N+s+it)*u);
 A G=(ab(br-hr*b0)+ab(m*(m+s+it)))/(N+1);
 A den=M-2-G;
 check(0<den,"Volterra positivity");
 A eh=up(res/den);H=err(H,eh/(N+1));Hd=err(Hd,eh*(1+ratio(-m,N+1)));
 int K=2*M+6*R+int(4*R*p.val());
 Z f=1,fm=0,F=1,Fd=0,div,offset=it+s;
 B=br+hr*(b0-1);
 for(int k=1;k<=K;k++){
  acb_add(B.a,B.a,hr.a,prec);
  acb_mul_si(term.a,fm.a,(k-2-m)*M,prec);
  acb_submul(term.a,B.a,f.a,prec);
  acb_add_si(div.a,offset.a,k,prec);acb_mul_ui(div.a,div.a,k,prec);
  acb_div(term.a,term.a,div.a,prec);
  acb_add(F.a,F.a,term.a,prec); acb_addmul_ui(Fd.a,term.a,k,prec);
  acb_swap(fm.a,f.a);acb_swap(f.a,term.a);
 }
 check(2*(ab(br)+(p*R+M)*(K+3))<sq(A(K)),"Frobenius");
 A er=hi(ab(fm),ab(f));
 F=err(F,2*er);Fd=err(Fd,(2*K+8)*er);
 A power=exp(-t*pi()/2-M-R*p*sqrt(A(2)))*sq(ab(F*Hd-Fd*H))/(pow(A(R),J+2)*(sq(s)+sq(t)));
 Z d=1,dp=0;
 for(int k=0;k<J;k++){
   Z dn=(beta+h*ratio(2*k+1-J,2))*d-I*(k-J)*k*(k-s+it)*dp; dp=d;d=dn;
 }
 check(arb_contains_zero(acb_imagref(d.a)),"real TS");
 check(t<0,"negative band");
 return d.re()*power*(J==1?t:J==2?A(1):1/(1+sq(t)))-t/(exp(2*pi()*t)-(J==1?-1:1));
}
