#pragma once
#include "mesh.hpp"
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
