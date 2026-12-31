#pragma once
// exact finite-spin contour in the coordinate u = x + iH, phi = 2 kappa u, kappa^2 = eps sqrt(M)/4 (kappa = 0 is the reduced model)
#include "base.hpp"
inline A slab(int i,int n){return hull(q(i,n),q(i+1,n));}
inline A square(A x){A a=sq(x);arb_nonnegative_part(a.a,a.a);return a;}
inline A norm2(Z x){return square(x.re())+square(x.im());}
// sin(x)/x : Taylor polynomial with remainder |x|^8/9! cosh|x| when the ball is small, the library otherwise
inline Z sinc(Z x){A n=up(ab(x));if(n<1){Z y=x*x;Z r=1-y*(1-y*(1-y/42)/20)/6;return err(r,up(pow(n,8)*2/362880));}Z r;acb_sinc(r.a,x.a,prec);return r;}
inline Z ccos(Z x){Z r;acb_cos(r.a,x.a,prec);return r;}
// lower bound of the integrand 2G - C_+ - C_- on the box
inline A dens(A rho,A t,A m,A H,A kap,A x){
  const A m2=square(m);
  Z u(x,H),ku=u*kap,s1=sinc(ku*2),s2=sinc(ku),us=u*s1,ius=1/us;
  Z ZZ=u*u*s2*s2/2;
  Z f=(t+rho*ZZ+ZZ*ZZ)*ius, fp=rho+2*ZZ-ccos(ku*2)*ius*f;
  Z g0=m2*(9*square(kap)-15*ius*ius/4), g1=-4*I*m*fp;
  A F=f.re(),G=f.im(),L=1+norm2(f),D=(fp*conj(f)).re();
  A d=2*square(G)/L,b2=(sq(1+square(F))+2*square(F)*square(G)+square(square(G)))/L;if(!(up(d)<2))d=hull(0,2);if(A(3)<low(L))b2=L-d;
  A y=-10000; if(!(0<b2))return y;
  A v=m2*square(D*(1+d/L)-2*G*fp.im()/L)/b2;
  if(0<G)y=low((G*(1+g0.re())-F*g0.im()-(norm2(d+g0)+norm2(g1)+v)/(4*G))/b2);
  if(!(q(3,4)<G)){
    Z r=Z(2*G*G-d,-2*F*G)-g0;A g=0;
    for(int s:{1,-1})g=g+sqrt(up((norm2(r+s*g1)+v)/b2))/2;
    y=hi(y,low(2*G-g));
  }
  return y;
}
