#include "front.hpp"
// q = Q/omega^2, t = physical t/omega, u = 1/omega.
struct Scaled {
 B b0,b2,x,u;C b1,p,q;
 Scaled(B d,B t,B E,B eps,bool thermal):u(eps){
  x=PI()*(4+(thermal?t+absolute(t):B()));
  b0=4+4*d-sqr(d)+2*d*t-E-sqr(u)/4;b2=sqr(d);
  b1=4*d*C(1,sp()*u/2);
  p=sqr(C(4+t,-sp()*u))+sqr(u)/4;q=sqr(C(t,sp()*u))+sqr(u)/4;
 }
};
struct ScaledApprox{
 double b0,b2;ZD b1,p,q;
 ScaledApprox(const Scaled&v):b0(nearval(v.b0)),b2(nearval(v.b2)),b1(nearval(v.b1)),p(nearval(v.p)),q(nearval(v.q)){}
 ZD eval(const Quick::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
// Corners in the small variables, after extracting omega.
B rate(B a,B b,B s,B t,B l,B r,B v,B u,int h,int N,bool thermal){
 const Quick&g=quick(h,N);B H=g.H;
 vector<Scaled> corners;
 for(B d:{a,b})for(B y:{s,t})for(B e:{l,r}){
  corners.emplace_back(d,y,e,v,thermal);corners.emplace_back(d,y,e,u,thermal);
 }
 Scaled centerV((a+b)/2,(s+t)/2,(l+r)/2,(v+u)/2,thermal);
 B Rt=sqr(t-s)/4,Ru=sqr(u-v)/4;
 B Xerr=0,eplain=sqr(b-a)/4*sqr(H)+Ru/4;
 B eplus=Rt+Ru*B(3)/4,eminus=eplus;
 vector<double>A(N+1),dv(N),delta(N),amin(N),V(N+1);
 ScaledApprox seed(centerV);
 for(int j=0;j<N;j++){
  A[j]=sqrt(max(1e-10,abs(seed.eval(g.nodes[j]))));
  require(A[j]>1e-6&&A[j]<256);
 }
 A[N]=A[0];
 double Xp=up(eplain),Yp=up(eplus),Qp=up(eminus),R=0;
 for(int i=0;i<N;i++){
  double m=min(A[i],A[i+1]),b=abs(A[i+1]-A[i]);
  amin[i]=m;delta[i]=b;dv[i]=(b/g.lo)*(b/g.lo);
  const auto&t=g.nodes[i];
  R+=(Xp+Yp*t.p0+Qp*t.q0)/(2*m);
 }
 B maxG=-10000;
 for(const auto&t:corners){
  double M=up(bound(t.b1)*H+t.b2*(4*sqr(H)-2)),P=up(bound(t.p)),Q=up(bound(t.q)),uu=up(sqr(t.u));
  ScaledApprox pot(t);
  for(int j=0;j<N;j++){
   ZD tmp=A[j]*A[j]+pot.eval(g.nodes[j]);
   double a=abs(tmp.real())+5e-8,b=abs(tmp.imag())+5e-8;
   V[j]=a*a+b*b;
  }
  V[N]=V[0];
  double tot=0;
  for(int i=0;i<N;i++){
   double der=dv[i]*uu, U=sqrt(V[i]+der)/(2*A[i]),W=sqrt(V[i+1]+der)/(2*A[i+1]);
   const auto&node=g.nodes[i];
   double cur=M+P*node.dp+Q*node.dq+2*dv[i];
   tot+=(U+W)/2+(delta[i]*(abs(U-W)+1e-10*(U+W))/6+g.hi*g.hi*cur/24)/amin[i];
  }
  double val=(tot+R)*g.hi*(1+1e-9)+1e-20;
  require(isfinite(val)&&val>=0);
  maxG=large(maxG,realball(val)-t.x);
 }
 return upper(maxG+Xerr);
}
