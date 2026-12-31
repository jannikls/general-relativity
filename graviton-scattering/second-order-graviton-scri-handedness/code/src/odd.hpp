#pragma once
#include "radial.hpp"
struct Jet {
 C v,d,dd,ddd;
 Jet(C q,C t=0,C u=0,C z=0):v(q),d(t),dd(u),ddd(z){}
 Jet(long q=0):v(q){}
 Jet operator-()const{return {-v,-d,-dd,-ddd};}
 const C& operator[](int k)const{return k==0?v:(k==1?d:(k==2?dd:ddd));}
};
Jet operator+(const Jet& x,const Jet& y){return {x.v+y.v,x.d+y.d,x.dd+y.dd,x.ddd+y.ddd};}
Jet operator-(const Jet& x,const Jet& y){return x+(-y);}
Jet operator*(const Jet& x,const Jet& y){return {x.v*y.v,x.d*y.v+x.v*y.d,x.dd*y.v+2*x.d*y.d+x.v*y.dd,x.ddd*y.v+3*x.dd*y.d+3*x.d*y.dd+x.v*y.ddd};}
Jet operator/(const Jet& x,const Jet& y){
 C v=x.v/y.v,d=(x.d-v*y.d)/y.v;
 C dd=(x.dd-2*d*y.d-v*y.dd)/y.v;
 return {v,d,dd,(x.ddd-3*dd*y.d-3*d*y.dd-v*y.ddd)/y.v};
}
using Fields=array<Jet,7>;
Fields metric(C R,C A,Y Z,bool odd){
 C F=lapse(R);
 Jet r(R,F,2*F/(R*R),4*F/(R*R*R*R)-4*F*F/(R*R*R)),f=1-2/r,a(A);
 Jet V=odd?f*(6-6/r)/r/r:2*f*(12*r*r*r+12*r*r+18*r+9)/(r*r*r*(2*r+3)*(2*r+3));
 C y=F*Z.d,acc=A*A+V.v;
 Jet z(Z.v,y,acc*Z.v,acc*y+V.d*Z.v),dz(y,z.dd,z.ddd,acc*z.dd+2*V.d*y+V.dd*z.v);
 if(odd)return {0,0,0,0,-(f*z+r*dz)/(2*a),0,-2*f*z/(a*r)};
 Jet h=3/(2*r+3),k=-h*f*z/r;
 return {r*V*z/2-f*h*dz,-f*(a*h+V/(2*a))*z,-r*V*z/2-f*h*dz,r*r*k,r*z/2,-f*dz/(2*a),-f*z/2};
}
#include "odd_generated.hpp"
struct OddSource {
 Mode E,B,P;
 C operator()(C r,Y e,Y o)const{
   C a=-I()*E.w,b=-I()*B.w; bool bb=E.kind=='B';
   return (bb?odd_bb:odd_ee)(r,lapse(r),a,b,metric(r,a,e,bb),metric(r,b,o,bb));
 }
};
