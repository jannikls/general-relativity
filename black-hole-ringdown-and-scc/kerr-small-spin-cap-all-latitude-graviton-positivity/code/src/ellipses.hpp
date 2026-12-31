#pragma once
#include "base.hpp"
A bin(double d){A x;arb_set_d(x.a,d);return x;}
A big(Z x){return up(ab(x));}
const int axes=3, ns=12;
struct EBound{A value,initial;};
// Majorant for the analytic surrogate with initial data at fixed h=.01 exp(-i pi/4).
// Simultaneous |e|<=.001 and one complex parameter at a time.
EBound propagate(Z p,Z t,Z be,A x,A y,A T0,A P1,A B0){
 const A e=q(1,1000);Z w=Z(1,1)/sqrt(A(2));
 A ln=err(A(0),up(ab(be))*q(114,10000));vector<A> G{x};double l0=arf_get_d(arb_midref(x.a),ARF_RND_NEAR);
 while(l0<100){l0=min(100.,l0*1.01);G.push_back(bin(l0));}
 A U=4,J=q(3,100);
 for(int n0=int(G.size())-1;n0>0;n0--){
   A l=G[n0-1],h=G[n0],r=hull(l,h),dx=h-l;Z z=w*r,P0=t+p*z+z*z,P2=p+2*z,v=z*P2/P0;
   Z zs=3*v/2+I*be*z/P0,z2s1=3*(2*z*z/P0-v*v)/2-I*be*z*z*P2/(P0*P0);
   A V=big((zs*zs+z2s1-zs)/z)+big(zs)/900,rate=up((3*v+2*I*be*z/P0-1+I*P0).re()/r)+(1+big(P0))/900;
   A gr=up(exp(rate*dx)),g=hi(1,gr),L=g*dx,K=L*dx;
   if(rate< -q(1,100000)){
    L=up((1-exp(rate*dx))/(-rate));K=up((exp(rate*dx)-1-rate*dx)/sq(rate));
   }
   A den=1-K*V/l;check(0<den,"outer step");U=up((U+L*J)/den);J=up(gr*J+L*V*U/l);
   ln=ln+up((-I*be*w/P0).re())*dx;
 }
 Z z=w*x,P0=t+p*z+z*z;A a=big(P0),cs=up(a*sqrt(a)*exp(ln)),sg=big(3*(p+2*z)/P0/2+I*be/P0);
 A f=1,fm=0,F=1,Fd=2+T0;
 for(int j=1;j<=160;j++){A kl=2+j-y,ku=2+j+T0;A n1=(B0+P1*(ku+q(5,2))+e*(ku+1)*(ku+4))*x*f+sq(x)*(ku+5)*fm;A g=up(n1/(j*kl));fm=f;f=g;F=F+f;Fd=Fd+ku*f;}
 F=F+6*(f+fm);Fd=Fd+(6*160+64+6*T0)*(f+fm);A q1=up(e*x);check(q1<q(1,2),"u");A g=1/(1-q1);
 A fac=exp((1+T0)*q1*g+P1*x*g+sq(x)*g/2);
 A cost=up(cs*fac*(U*Fd+x*F*(sg*U+J))/(2-y));
 check(arb_is_finite(cost.a),"ellipse majorant");
 return {cost,cs};
}
void jetcheck(){
 A R=q(11,1000),e=q(1,1000),p=q(3,10),b=18,t=3,ml=1,mp=0,W=1,D=0;
 for(int j=1;j<=69;j++){
   int i=j-1;A B=b+abs(3-2*i)*(t*e+p/2)+abs(2*i*(i-3)+3)*e,C=abs(j-5)*(abs(j-3)+t);
   A mn=up((B*ml+C*mp)/(q(999,1000)*j));W=W+mn*pow(R,j);D=D+j*mn*pow(R,j-1);mp=ml;ml=mn;
 }
 printf("initial jet W, derivative, last two coefficients ");W.print(7);D.print(7);mp.print(7);ml.print(7);puts("");
 check(W<q(15,10)&&D<40&&ml+mp<pow(A(10),65),"initial data");
}
A ellipse(int j,int k,int i){
 A p1=q(185,100000),x=q(5,2);
 Z B(hull(j-6,j-5)),t(hull(q(i-6,4),q(i-5,4))),p(hull(0,p1));A y=0,T0=q(3,2),P1=p1,B0=A(max(abs(j-6),abs(j-5)));
 // axes 8, 5/2, 400; each rectangle contains the whole ellipse or its indicated slice
 if(k==0){B=Z(hull(j-6-q(49,32),j-5+q(49,32)),hull(-q(63,32),q(63,32)));B0=B0+2;}
 if(k==1){t=Z(hull(q(87*(i-6),240),q(87*(i-5),240)),hull(-q(63,40),q(63,40)));y=q(63,40);T0=q(27,10);}
 if(k==2){p=Z(hull(-101*p1,102*p1),hull(-101*p1,101*p1));P1=150*p1;}
 return propagate(p,t,B,x,y,T0,P1,B0).value;
}
