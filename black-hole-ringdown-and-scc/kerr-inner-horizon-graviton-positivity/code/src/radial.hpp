// the angular and radial library Frobenius reference kernel.
#pragma once
#include "angular.hpp"
// Y=Delta^s R_s. Power series about either horizon, evaluated a distance d
// away. Keep phases common to both outer columns out of the computation.
struct Jet {Vec y; B val,der;};
Jet series(const Kerr&k,int s,int m,int side,bool ingoing,C w,C Q,bool box=false,bool deep=false,bool outside=false){
 C i(0,1),iw=i*w; B D=2*side*k.d,r=1+D/2,step=outside?D/2:-D/2;
 C K=2*r*w-m*k.a,K2=2*(2-r)*w-m*k.a;
 C mu=ingoing?-i*K/D:s+i*K/D,nu=s-i*K2/D,tot=mu+nu;
 C A=2*(tot+1-s)+2*D*iw;
 C B0=tot*(tot+1-2*s)+D*iw*(2*mu+1-s)+4*sqr(w)*(r+1)-2*m*k.a*w+2*s*iw*(r-1)-Q+s*(s-1);
 C B1=2*iw*(tot+1)+4*sqr(w);
 C den0=2*mu-s;
 C h(1),j,U(1),T;
 B a1=1,a2,S=1,R;
 int N=deep?bits+84:150+int(10*bound(w).guess());
 B q=B(4)/5;
 while(true){
  B n=N+1;
  if(n>bound(den0)&&n*(n+bound(A))+bound(B0)+k.d*(2*n*bound(w)+bound(B1))/q<2*q*n*(n-bound(den0)))break;
  N+=32;require(N<12000);
 }
 for(int n=1;n<=N;n++){
  C b=(n-1)*(A+n-2)+B0,c=step*(B1+2*(n-2)*iw),div=2*n*(den0+n);
  if(box){
   B low=floorMag(div);require(low>0);
   B next=bound((bound(b)*a1+bound(c)*a2)/low);
   a2=a1;a1=next;S=S+next;R=R+n*next;
  }else{
   C next=(b*h+c*j)/div;
   j=h;h=outside?-next:next;U=U+h;T=T+n*h;
  }
 }
 B M=box?large(a1,q*a2):large(bound(h),q*bound(j));
 B tail=4*M,dt=(4*N+20)*M;
 C ld=mu+nu*(step/(D+step))+iw*step;
 B pref=powi(1+step/D,s)*(ingoing?B(1):powi(k.d,s));
 if(box)return {{},bound(pref*(S+tail)),bound(pref*(R+dt+bound(ld)*(S+tail)))};
 C y=inflate(U,tail);
 // For interior ingoing/outgoing interference restore relative d^mu phase separately.
 return {{pref*y,(k.d/step)*pref*(inflate(T,dt)+ld*y)},{},{}};
}
template<class T>T star(int s,int m,B a,B d,T w,T Q){
 T c=a*w,L=sqr(Q)+4*m*c-4*sqr(c);
 if(!s)return T(1);
 if(s==1)return L;
 return L*(sqr(Q-2)+36*m*c-36*sqr(c))+(2*Q-1)*(96*sqr(c)-48*m*c)+144*sqr(w*d);
}
