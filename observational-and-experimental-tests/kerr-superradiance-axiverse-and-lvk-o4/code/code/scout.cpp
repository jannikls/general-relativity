// Fast locator only. Nothing here participates in an interval proof.
#include <complex>
#include <cmath>
using Z=std::complex<double>;
extern "C" void locate(double a, int m, double u, double *out){
 const double b=sqrt(1-a*a), d=2*b, r=1+b;
 Z i(0,1);
 auto eval=[&](Z nu){
   Z k=2.*u*u/(nu+sqrt(nu*nu+8.*u*u)), w=sqrt(u*u-k*k), e=a*a*k*k;
   Z P=(2.*r*w-a*m)/d,Q=P-2.*w,p=-i*P,H=1.-nu,t=k*d;
   auto g=[m](int l){return double((l+1)*(l+1)-m*m)/((2*l+1)*(2*l+3));};
   Z lam=double(m*(m+1));
   for(int j=0;j<7;j++){
     Z f=0.;
     for(int l=m+18;l>m;l-=2)
       f=1./(double(l*(l+1))+e*(g(l)+g(l-1))-lam-e*e*g(l)*g(l+1)*f);
     lam=double(m*(m+1))+e*g(m)-e*e*g(m)*g(m+1)*f;
   }
   Z B=1.+2.*p,A=B+1.,U=2.*(2.*p+H+t),V=-B*(H+t)+4.*P*r*w-u*u*r*r-lam-a*a*w*w+2.*a*m*w;
   Z E=2.*(p-nu),F=(p-nu)*(p-nu)+Q*Q,s=sqrt(2.*t);
   int N=std::max(350.,std::min(4000000.,160./std::norm(s)));
   Z T=1.-s/sqrt(double(N));
   for(double n=N-1;n>=1;n--) T=(n*n+n*E+F)/(2.*n*n+n*U-V-(n*n+n*A+B)*T);
   return V+B*T;
 };
 Z x(out[0],out[1]), y=x+1.e-5,fy=eval(y);
 for(int j=0;j<25;j++){
  Z fx=eval(x), h=fx*(x-y)/(fx-fy);
  if(abs(h)<2.e-12 || abs(fx)<5.e-13) break;
  y=x;fy=fx;x-=h;
  if(abs(h)>0.8) break;
 }
 Z k=2.*u*u/(x+sqrt(x*x+8.*u*u)),w=sqrt(u*u-k*k);
 out[0]=x.real();out[1]=x.imag();out[2]=w.real();out[3]=w.imag();out[4]=abs(eval(x));
}
