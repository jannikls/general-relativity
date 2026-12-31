#pragma once
#include "base.hpp"
inline A slab(int i,int n){return hull(q(i,n),q(i+1,n));}
inline A square(A x){A a=sq(x);arb_nonnegative_part(a.a,a.a);return a;}
inline A norm2(Z x){return square(x.re())+square(x.im());}
inline A lam(A rho,A t,A m,A h,int n){
 A out=0; const A m2=square(m);
 for(int j=0;j<n*4;j++){
  A x=slab(j,n);
  Z u(x,h),u2=u*u,iu=1/u,iv=iu*iu;
  Z f=u2*u/4+rho*u/2+t*iu,fp=3*u2/4+rho/2-t*iv;
  Z g0=(1-JJ*JJ)*m2*iv/4,g1=I*m*(q(JJ,2)*(2*t*iv-q(3,2)*u2-rho));
  A F=f.re(),G=f.im(),L=1+norm2(f),D=(fp*conj(f)).re();
  A d=2*square(G)/L,b2=L-d;
  A v=m2*square(D*(1+d/L)-2*G*fp.im()/L)/b2;
  A y=-10000; if(!(0<b2))return y;
  if(0<G)y=low((G*(1+g0.re())-F*g0.im()-(norm2(d+g0)+norm2(g1)+v)/(4*G))/b2);
  if(!(q(3,4)<G)){
    Z r=Z(2*G*G-d,-2*F*G)-g0;
    A g=0;
    for(int s:{1,-1})g=g+sqrt(up((norm2(r+s*g1)+v)/b2))/2;
    y=hi(y,low(2*G-g));
  }
  out=out+y;
 }
 return low(out/n+pi()*t);
}
