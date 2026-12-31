#pragma once
#include "jobs.hpp"
struct Point{Eigen eigen;B val;};
// b for quadrature. In loss mode compute q |p| (n-y) to remove BOTH poles.
Point measure(const Kerr&k,int l,int m,B w,B rad,bool loss=false){
 bool box=!arb_is_zero(rad.x);
 B d=k.d,c=k.a*w,v=c+k.a*rad,dv=k.a*rad*(4+2*v),D=4*sqr(d);
 auto eig=angular(2,m,l,c,false,max(0,int(v.guess()*2-5)));
 require(4*dv<eig.gap);
 C z=inflate(C(w),rad),Q=inflate(C(eig.E),dv)+sqr(k.a*z)-2*m*k.a*z;
 C h=2*k.r*z-m*k.a,t=2*k.t*z-m*k.a;
 Jet a=series(k,2,m,1,false,z,Q,box),b=series(k,2,m,-1,false,z,Q,box);
 C F=star(2,m,k.a,d,z,Q);
 B X=PI()*lower(t.real())/d;
 if(!box){
  B H=h.real(),K=t.real(),p=H/(2*k.r),q=K/(2*k.t);
  B I=norm(wedge(a.y,b.y))*sqr(D)*F.real()/
    (2*k.r*(4*sqr(H)+D)*(4+sqr(H/d))*powi(d,4)/4*16*K*(D+sqr(K))*(D+4*sqr(K)));
  require(F.real()>0&&q>0);
  B T=p*coth(PI()*p/k.h)/2;
  B val=loss?q*(I+p/2-T):(I+p/2)*tanh(PI()*K/(2*d))-T;
  require(arb_is_finite(val.x));return {eig,val};
 }
 auto pairmag=[](C t,B x){return floorMag(t+C(0,x))*floorMag(t-C(0,x));};
 B den=2*k.r*4*pairmag(h,d)*pairmag(h,2*d)*sqr(d)/4*64*(loss?2*k.t:floorMag(t))*pairmag(t,2*d)*pairmag(t,d);
 require(den>0);
 B I=sqr(a.val*b.der+a.der*b.val)*sqr(D)*bound(F)/den;
 B P=bound(h)/(2*k.r);
 require(rad<k.h);
 B thermal=k.h/PI()+PI()*sqr(P)/(3*k.h*(1-sqr(rad/k.h)));
 if(loss)return {eig,bound(I+bound(t)*(P+thermal)/(4*k.t))};
 require(X>0);
 return {eig,bound(4*sqr(2+bound(eig.E)+dv+sqr(v)+4*v)*((I+P/2)*coth(X/2)+thermal/2))};
}
pair<B,B> band(const Kerr&k,int l,int m,int start,int stop){
 return {large(m*k.o+start*k.d/(200*k.t),m*k.u-3*k.h),m*k.u+B(stop)*k.h/100};
}
