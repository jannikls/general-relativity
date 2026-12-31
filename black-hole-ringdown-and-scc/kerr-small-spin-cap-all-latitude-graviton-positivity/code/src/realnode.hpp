#pragma once
#include "base.hpp"
// Evaluate the normalized amplitude itself at a *real* node, e = epsilon/2.
// W jet through 69, disk radius r=.12. Frobenius sum through 284.
Z sample(const A&p,const A&t,const A&beta,const A&e){
 constexpr int Q=68,J=284;
 const A R=q(12,100),ee=sq(e),r0=1+p*e+t*ee;
 const Z w=Z(1,-1)/sqrt(A(2)),it=I*t,h=e+w*R,z=1/h;
 Z a=0,b=1,W=1,Wd=0,u,y,jt,v;
 Z B0=w*(Z(beta)+3*e+3*I*(t*e+p/2))*R,inc=w*(-4*e-2*I*(t*e+p/2))*R;
 const Z step=w*4*e*R,c0=w*w*sq(R),d0=Z(-ee,-r0);
 Z den=d0;
 for(int j=1;j<=Q+1;j++){
  acb_mul(u.a,B0.a,b.a,prec);
  acb_add_si(jt.a,it.a,3-j,prec);
  acb_mul(y.a,jt.a,c0.a,prec);acb_mul_si(y.a,y.a,5-j,prec);
  acb_addmul(u.a,y.a,a.a,prec);
  acb_div(u.a,u.a,den.a,prec);acb_div_si(u.a,u.a,-j,prec);
  acb_add(W.a,W.a,u.a,prec);acb_addmul_si(Wd.a,u.a,j,prec);
  acb_swap(a.a,b.a);acb_swap(b.a,u.a);
  acb_add(B0.a,B0.a,inc.a,prec);acb_add(inc.a,inc.a,step.a,prec);
  arb_add(acb_realref(den.a),acb_realref(den.a),ee.a,prec);
 }
 // a,b contain c_Q R^Q, c_{Q+1} R^{Q+1}. delta > 7.
 A rem=up((ab(B0)*ab(b)+sq(R)*(A(5000)*ab(a)+5000*ab(b)))/(7*R));
 W=err(W,rem/(Q+1));Wd=err(Wd,rem);
 // k=nu+j, b0=k-1. Difference of b0(3-b0) is 2-2 b0.
 Z nu=2-it,f=1,fm=0,F=1,Fd=nu,co=z*(Z(beta)+I*p*(nu-q(3,2))+e*nu*(3-nu));
 Z inc2=z*(I*p+e*(2-2*nu)),step2=-2*e*z,iz=I*z*z;
 for(int j=1;j<=J;j++){
  acb_mul(u.a,co.a,f.a,prec);acb_add_si(jt.a,nu.a,j-5,prec);
  acb_mul(y.a,jt.a,iz.a,prec);acb_addmul(u.a,y.a,fm.a,prec);
  acb_add_si(jt.a,jt.a,5,prec);acb_mul_si(v.a,jt.a,-j,prec);acb_div(u.a,u.a,v.a,prec);
  acb_add(F.a,F.a,u.a,prec);acb_addmul(Fd.a,jt.a,u.a,prec);
  acb_swap(fm.a,f.a);acb_swap(f.a,u.a);
  acb_add(co.a,co.a,inc2.a,prec);acb_add(inc2.a,inc2.a,step2.a,prec);
 }
 A er=hi(ab(fm),ab(f));
 F=err(F,6*er);Fd=err(Fd,(6*J+80)*er);
 Z ez=e*z,L=0,L2=0;
 for(int k=11;k>=0;k--){L=L*ez+q(1,k+1);L2=L2*ez+q(1,k+2);}
 L=err(L,pow(A(10),-74));L2=err(L2,pow(A(10),-74));
 Z factor=exp(ez*L*(1+it)+z*L*(I*p)+z*z*L2*I)*z*z*z/nu;
 return sqrt(r0*(sq(r0)+sq(ee)))*factor*(W*(Fd-F*3)+h*Wd*F/(w*R));
}
