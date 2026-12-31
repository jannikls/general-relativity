#pragma once
#include "real.hpp"
inline C widen(C y,R e){acb_add_error_arb(y.z,e.z);return y;}
struct State{C y,D;};
struct Mode{
 int l,type;
 R q,d,p,m,x,z,L,b,H;
 Mode(const char*Q,int l_,int type_):l(l_),type(type_),
 q(sq(R(Q))),d(sqrt(1-q)),p(1+d),m(1-d),x(pi()*sq(p)/d),z(pi()*sq(m)/d),
 L(l*(l+1)),b(type==0?R(-2):3+(type==1?-1:1)*sqrt(9+4*q*(L-2))),H((type?4:-2)*q){}
 R U(R r){return (L+abs(b)/r+abs(H)/sq(r))/sq(r);}
 R f(R r){return (r-p)*(r-m)/sq(r);}
 R J(R r){return (L+abs(b)/(2*r)+abs(H)/(3*sq(r)))/r;}
 R tort(R r){return r+(sq(p)*log(abs(r-p))-sq(m)*log(abs(r-m)))/(2*d);}
 // absolute convergence majorant for the regular horizon germ
 std::pair<R,R> germ(R rh,R h,R W,R K,bool outer){
  R a=sq(rh)/(2*d), B=1+sq(outer?m:p)/(2*d*(2*d-h)),A=a+h*B,T=K*U(rh-h);
  R y=exp(2*(sqrt(A*T*h)+K*W*B*h));
  return {y,sqrt(T*h/A)*y};
 }
 // Evaluate the stripped incoming polynomial and its residual in u=(r-r0)/h.
 State step(State v,R r,R h,R w,int N,bool hor,bool outer){
  R t=r+h;
  R r2=sq(r),h2=sq(h),dh=2*(r-1)*h,delta=hor?R(0):(r-p)*(r-m);
  R X[3]={r2,2*r*h,h2},Y[3]={delta,dh,h2},P[5],V[3]={-L*r2+b*r-H,(b-2*L*r)*h,-L*h2};
  C K(0,-2*w),B[5]; R Z[5];
  for(int j=0;j<3;j++)for(int k=0;k<3;k++){
   P[j+k]=P[j+k]+X[j]*Y[k];Z[j+k]=Z[j+k]+X[j]*X[k];
  }
  for(int k=0;k<5;k++){
   P[k]=P[k]/h;
   B[k]=K*Z[k];
   if(k<3){B[k]=B[k]+2*X[k];V[k]=V[k]*h;}
  }
  B[0]=B[0]-2*q*r;B[1]=B[1]-2*q*h;
  std::vector<C> a(N+1);a[0]=v.y;if(!hor)a[1]=v.D*h/f(r);
  C inv=hor?C(0):C(-1)/P[0];
  R S(0);
  for(int i=0;i<=N+3;i++){
   C T;
   for(int k=hor?2:1;k<=5;k++){
    int j=i+2-k;if(j<0||j>N)continue;
    C co=B[k-1]*j;
    if(k<5)co=co+P[k]*(j*(j-1));
    if(k>=2 && k<=4)co=co+V[k-2];
    T=T+co*a[j];
   }
   int j=i+(hor?1:2);
   if(j<=N)a[j]=hor?-T/((P[1]*(j-1)+B[0])*j):inv*T/(j*(j-1));
   else S=S+upper(T)/(i+1);
  }
  C y,D;for(int j=0;j<=N;j++){y=y+a[j];D=D+a[j]*j;} D=D*f(t)/h;
  R low=h>0?r:t; S=S/power(low,4);
  R dy,dD;
  if(hor){
   // first forcing has positive order. Apply the majorant from its first power.
   R u=abs(h),A=sq(r)/(2*d)+u*(1+sq(outer?m:p)/(2*d*(2*d-u)));
   R B=1+sq(outer?m:p)/(2*d*(2*d-u)),G=U(r-u);
   R k=sqrt(A/(G*u));
   R e=2*S*k*exp(2*(sqrt(A*G*u)+w*B*u));
   dy=e;dD=e/k;
  }else{
   R j=abs(J(t)-J(r)),dx=abs(tort(t)-tort(r)),g=sqrt(sq(w)+j/dx);
   R e=S*exp(j/g);dy=e/g;dD=e*(1+w/g);
  }
  return {widen(y,dy),widen(D,dD)};
 }
 State start(bool outer,R end,R w,int order){
  R rh=outer?p:m,h=end-rh;
  State v{1,0};
  if(!(type==0&&l>=7&&!outer)&&abs(h)<rh*R("0.48"))return step(v,rh,h,w,order,true,outer);
  R first=h/2;
  v=step(v,rh,first,w,order,true,outer);
  R r=rh+first;
  for(int j=0;j<3;j++){
   R t=j==2?end:r+first/3;
   v=step(v,r,t-r,w,order,false,outer);r=t;
  }
  return v;
 }
 State far(R r,R w,int M){
  C K(0,2*w); std::vector<C> c(M+1); c[0]=1;R S;
  C u(1),v;
  for(int n=1;n<=M+3;n++){
   C T;
   if(n<=M+1)T=T+(n*(n-1)-L)*c[n-1];
   if(n>=2&&n<=M+2)T=T+(b-2*n*(n-2))*c[n-2]/r;
   if(n>=3)T=T+(q*((n-3)*n)-H)*c[n-3]/sq(r);
   if(n<=M){c[n]=T/(K*n*r);u=u+c[n];v=v-c[n]*n;}
   else S=S+upper(T)/(n*r);
  }
  R e=S*exp(J(r)/(2*w));return {widen(u,e/w),widen(v*f(r)/r,2*e)};
 }
 std::pair<C,C> node(R w,int order){
  State a=start(true,1,w,order),b0=start(false,1,w,order);
  C I=a.y*b0.D-b0.y*a.D;
  R r=p+d;
  State v=start(true,r,w,order); R E0(0),g0=w;
  int M=order/2;
  R R0=maxR(r+3,(M+2*l+8)/(2*w));
  for(int steps=0;;steps++){
   need(steps<400,"long march");
   R h=(r-p)*R("0.26");
   bool last=!(r+h<R0);if(last)h=R0-r;
   R j=abs(J(r+h)-J(r)),dx=abs(tort(r+h)-tort(r)),g=sqrt(sq(w)+j/dx);
   C y,D;acb_get_mid(y.z,v.y.z);acb_get_mid(D.z,v.D.z);
   E0=(E0*maxR(1,g/g0)+(g+w)*upper(y-v.y)+upper(D-v.D))*exp(j/g);g0=g;
   v=step({y,D},r,h,w,order*2/3,false,true);
   if(last)break;r=r+h;
  }
  v.y=widen(v.y,E0/g0);v.D=widen(v.D,2*E0);
  State o=far(R0,w,M);
  C E=v.y*(o.D+C(0,2*w)*o.y)-v.D*o.y;
  return {I,E};
 }
};
