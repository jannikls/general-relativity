#pragma once
#include "jet.hpp"
B thetaCap(B l,B m,B c){
 B s=sp(),v=sqr(c)+spin2*c,w=c<s?spin2*c:(v+sqr(s))/2;
 B b=large(w,l+B(1)/2);
 B g=(sqr(b)+sqr(w))*(PI()/(2*b)+sqrt(l*(l+1)+w+b+B(1)/4)/sqr(b));
 if(absolute(m)>s)g=small(g,(l*(l+1)+v)/(absolute(m)-s));
 return upper(g);
}
B thermal(B x,B y){
 B bos=x>0?x/expm1(2*PI()*x):1/(2*PI());
 if(spin2==2)return bos;
 return small(bos,small(B(45)/1000,y/(1+exp(2*PI()*x))));
}
// Suppress both ordinary and fermionic sub-threshold transmission by the
// Wronskian comparison. Use the same lower Stirling factor for +/- s.
B transmit(B l,B m,B chi,B whi,B dHi,B aHi,B sigLo,B Xhi){
 B b2=sqr(l+B(1)/2)-2*sqr(sp())-spin2*chi-(15+sqr(aHi))*sqr(whi)/2;
 if(!(b2>B(9)/4&&whi>0))return 1;
 B b=sqrt(lower(b2)),D=dHi*whi;
 B M=lower(sqrt(1-1/sqr(b))*(2*b-1)/(2*b+1)*exp(PI()*sigLo-D+2*b*(log(4*b/D)-1)));
 if(!(M>1))return 1;
 B E=exp(2*Xhi);
 return upper(small(1,(E+(spin2==1?1:-1))/(E+M)));
}
B ucost(B l,B m,B Z,B t,B R){
 B W=freq(Z,t,m)/2,X=PI()*Z*(2*m+Z*t);
 if(upper(W)<0||(spin2==2&&upper(X)<0))return 0;
 B x=large(0,lower(absolute(t))),y=bound(t),cost=thermal(x,y);
 if(spin2==2&&lower(X)>0){
  B A=lower(R+2*exp(-2*X)*cosh(PI()*t));
  if(A>0)return 0;
  B fac=x>0?x/(2*sinh(PI()*x)):1/(2*PI());
  cost=small(cost,large(0,-A)*fac/(-expm1(-2*lower(X))));
 }else if(spin2==1){
  B h=0;
  if(upper(t)>0)h=large(h,-lower(R));
  if(lower(t)<0)h=large(h,upper(R));
  if(!(h>0))return 0;
  cost=small(cost,h*y/(2*cosh(PI()*x)*(1+exp(-2*upper(X)))));
 }
 if(m<6&&cost>decimal("1e-12")){
  Kerr k(Z);
  cost=cost*transmit(l,m,upper(k.a*W),upper(W),upper(k.d),upper(k.a),lower(2*W+t),upper(X));
 }
 return upper(cost);
}
