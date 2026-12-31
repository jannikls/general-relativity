#pragma once
#include "ball.hpp"
// F is the exponent-zero branch. Return B for the sectorial solution
// S_s(z) ~ z^(2s-1). The matching ray is z=exp(i*pi/4) R.
inline Z coeff(int j,const A&t,const A&lam,int R=12){
 A s=A(j)/2; int m=j-1; Z it=I*t, v=Z(1,1)/sqrt(A(2)), b=v*lam, br=b*R;
 int N=R*R;
 Z h=1,hm=0,H=1,Hd=m;
 for(int k=1;k<=N;k++){
   int e=m-k+2;
   Z hn=-(br*h+e*(e-s+it)*hm)/(k*R*R);
   hm=h;h=hn;H=H+h;Hd=Hd+(m-k)*h;
 }
 A res=ab(br*h+(m+1-N)*(m+1-N-s+it)*hm)+ab((m-N)*(m-N-s+it)*h);
 A G=(ab(br)+ab(m*(m-s+it)))/(N+1);
 A den=R*R-5-G;
 check(0<den,"Volterra");
 A eh=up(res/den);
 H=err(H,eh/(N+1)); Hd=err(Hd,eh*(1+A(std::abs(m))/(N+1)));
 int J=3*N+32;
 Z f=1,fm=0,F=1,Fd=0,fn,div,itms=it-s;
 for(int k=1;k<=J;k++){
   acb_mul_si(fn.a,fm.a,(k-2-m)*N,prec);
   acb_submul(fn.a,br.a,f.a,prec);
   acb_add_ui(div.a,itms.a,k,prec); acb_mul_ui(div.a,div.a,k,prec);
   acb_div(fn.a,fn.a,div.a,prec);
   acb_swap(fm.a,f.a); acb_swap(f.a,fn.a);
   acb_add(F.a,F.a,f.a,prec);acb_addmul_ui(Fd.a,f.a,k,prec);
 }
 check(2*(ab(br)+N*(J+6))<sq(A(J-2)),"Frobenius");
 A M=hi(ab(fm),ab(f));
 F=err(F,2*M);Fd=err(Fd,(2*J+8)*M);
 Z zpow=exp((s-1+it)*Z(log(A(R)),pi()/4)-A(N)/2);
 return zpow*(F*Hd-Fd*H)/(s-it);
}
inline A number(int j,const A&t,const A&l,int R=12){
 Z B=coeff(j,t,l,R),C=j?coeff(-j,t,l,R):B;
 Z n=I*(A(j)/2-I*t)*B*conj(C)*(j%2?-1:1);
 check(arb_contains_zero(acb_imagref(n.a)),"non-real current");
 return n.re();
}
