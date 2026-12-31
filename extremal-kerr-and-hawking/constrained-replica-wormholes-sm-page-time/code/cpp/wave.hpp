#pragma once
#include "common.hpp"
namespace wave {
// Family labels are twice the spin. For spinors l = K-1 (j=l+1/2).
struct Mode {
  int spin,l;
  bool dirac()const{return spin==1;}
  int K()const{return l+1;}
  int L()const{return dirac()?K()*K():l*(l+1);}
  int C()const{return dirac()?0:1-spin*spin/4;}
  int deg()const{return 2*l+1+int(dirac());}
  R V(R z)const{
    if(dirac())return K()*sq(z)*sqrt(1-z)*(K()*sqrt(1-z)-1+3*z/2);
    return (1-z)*z*z*(L()+C()*z);
  }
  R W(R z)const{return K()*z*sqrt(1-z);}
  // twice the recurrence factors
  int last(int n)const{return (n-2)*(2*n-(dirac()?3:0))+2*C();}
  int prev(int n)const{return (n-1)*(2*n-(dirac()?2:0))-2*L();}
};
struct Pair { Z h, dx; };
Pair left(Mode a,R w,bool deep){
  const int m = deep?140:80;
  Z x=0,b=1,s=1,d=0;
  for(int n=1;n<=m;n++){
    int t=(n-1)*(4*n-(a.dirac()?4:0))+2*(a.L()+a.C());
    Z c=(t*b - a.last(n)*x/4)/(Z(2*n-int(a.dirac()),-4*w)*(4*n));
    s=s+c; d=d+n*c;
    x=b;b=c;
  }
  require(a.L()<=100 && m>=80,"horizon majorant");
  R e=top(norm(x),norm(b));
  return {inflate(s,2*e),inflate(d,(2*m+6)*e)*Z(frac(9,16))};
}
R transport(R z,R w,Mode a,R eh,R ed){
  R path=2*(asinh(sqrt((1-z)/z))-asinh(sqrt(frac(1,3))));
  if(a.dirac())
    return upper(exp(a.K()*path)*(eh+ed/a.W(z)));
  R k=sqrt(w*w+a.V(z)), A=a.L()+std::max(a.C(),0);
  R peak=sqrt(w*w+A);
  R growth=exp(a.l?sqrt(A)*path:pi());
  return upper(growth*2*peak/k*((k+w)*eh+ed));
}
// Outgoing expansion at z=1/r. I controls the last two residual terms.
Pair right(Mode a,R w,bool deep){
  const int m=deep?156:62, scale=deep?84:34;
  R z=w/scale, zm=frac(3,4);
  require(z>0 && z<zm,"initial radius");
  Z x=0,b=1,s=1,d=0;
  for(int n=1;n<=m;n++){
    Z c=(a.prev(n)*b - Z(z*a.last(n))*x) / Z(0,4*n*scale);
    s=s+c; d=d+n*c; x=b; b=c;
  }
  R U=norm(a.prev(m+1)*b - Z(z*a.last(m+1))*x)/2;
  R V=z*norm(b)*a.last(m+2)/2,E;
  if(a.dirac()){
    // Sum spinor satisfies a scalar equation with potential W^2+W'.
    R delta=z*(U+V)/a.K();
    R err=2*delta*exp((a.L()+2*a.K())*z/w);
    R vec=err/w+(2*err+a.W(z)*err/w+delta)/w;
    R path=2*(asinh(sqrt((1-z)/z))-asinh(sqrt(frac(1,3))));
    E=upper(exp(a.K()*path)*vec);
  }else{
    R I=z*(U/(m+1)+V/(m+2));
    R err=I*exp((a.L()*z+a.C()*z*z/2)/w);
    E=transport(z,w,a,err/w,err);
  }
  const int N=deep?158:77;
  while(z<zm){
    R next=upper(z*frac(119,100))<zm ? mid(z*frac(119,100)) : zm;
    R h=(next-z)/z;
    require(h>0 && h<frac(20,100),"target step");
    R q=z/(1-z), p1=2-q,p2=1-2*q,p3=-q,F=a.dirac()?frac(1,2):R(1);
    Z b0(F*(2-3*z)/(1-z), -2*w/(z*(1-z)));
    R b1=F*(2-6*z)/(1-z), b2=-3*F*q,c0=-(a.L()+a.C()*z)/(1-z),c1=-a.C()*q;
    R D=frac(21,100);
    R test=D*(abs(p1)+norm(b0)/N)+sq(D)*(abs(p2)+abs(b1)/N+abs(c0)/(N*N))+
               power(D,3)*(abs(p3)+abs(b2)/N+abs(c1)/(N*N));
    require(test<1,"ordinary majorant");
    Z x0=0,x1=s,x2=d*Z(h), sum=x1+x2, der=x2;
    Z t1=Z(h*p1),t2=Z(h*h*p2),t3=Z(h*h*h*p3);
    Z u1=Z(h)*b0,u2=Z(h*h*b1),u3=Z(h*h*h*b2);
    Z v2=Z(h*h*c0),v3=Z(h*h*h*c1);
    for(int n=2;n<=N;++n){
      Z y=( ((n-2)*t1+u1)*(n-1)*x2
           +(((n-3)*t2+u2)*(n-2)+v2)*x1
           +(((n-4)*t3+u3)*(n-3)+v3)*x0 )/(-n*(n-1));
      sum=sum+y;der=der+n*y;
      x0=std::move(x1);x1=std::move(x2);x2=std::move(y);
    }
    R tau=h/D, factor=tau/(1-tau), e=top(norm(x0),top(norm(x1),norm(x2)));
    R es=radius(sum)+e*factor, ed=radius(der)+e*factor*(N+1/(1-tau));
    s=center(sum); d=center(der)*Z((1+h)/h);
    z=next;
    E=upper(E+transport(z,w,a,es,ed*(1+h)/h*z*(1-z)));
  }
  if(a.dirac())return {inflate(s,E),inflate(d*Z(-z*(1-z)),E*a.W(z))};
  R k=sqrt(w*w+a.V(z));
  return {inflate(s,E/k),inflate(d*Z(-z*(1-z)),2*E)};
}
Z wronskian(Mode m,R w,bool deep=false,bool even=false){
  auto a=left(m,w,deep),b=right(m,w,deep);
  if(m.dirac())return Z(0,2*w)*(a.h*b.h-a.dx*b.dx/Z(sq(m.W(frac(3,4)))));
  if(even){
    require(m.spin==4,"Zerilli channel");
    R n=(m.L()-2)/2,B=2*n*(n+1)/3,z=frac(3,4);
    R W=B+3*(1-z)*z*z/(2*n+3*z);
    auto transform=[&](Pair u,Z iw){
      Z p=u.dx+iw*u.h;
      Z h=(p+Z(W)*u.h)/(Z(B)+iw);
      Z dx=(Z(W*W-B*B-w*w)*u.h+Z(W)*p)/(Z(B)+iw)-iw*h;
      return Pair{h,dx};
    };
    a=transform(a,Z(0,-w)); b=transform(b,Z(0,w));
  }
  return a.h*b.dx-b.h*a.dx+Z(0,2*w)*a.h*b.h;
}
R gamma(Mode m,R w,bool deep=true,bool even=false){
  return 4*w*w/sq(abs(wronskian(m,w,deep,even)));
}
}
