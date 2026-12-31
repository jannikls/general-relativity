#include "compact.inc"
#include "mesh.hpp"
struct Param{
 B lo,hi,c,r;
 Param(B a,B b):lo(a),hi(b),c((a+b)/2),r((b-a)/2){}
 C pt(int i,int n,B R){
  if(R<1)return C(lo+(hi-lo)*i/n);
  B u=(2*i+1)*PI()/n,s=r/(2*cosball(PI()/n));
  return C(c+s*(R+1/R)*cosball(u),s*(R-1/R)*sinball(u));
 }
};
C box(C a,C b){return C(hull(a.real(),b.real()),hull(a.imag(),b.imag()));}
// Interpolate the potential in two real segment parameters, not the log norm.
struct V{
 C b0,b1,b2,p,q;B x;
 V(C z,C t,int m,B E){
  C e=m*z+(sqr(z)-1)*t/2,D=(1-2/(1+sqr(z)))*e;
  x=PI()*(2*e.real());
  b0=7*sqr(e)/4-E-B(1)/4;b2=sqr(D)/4;
  b1=D*(e+C(0,2));p=sqr(2*e+t-C(0,2))+B(1)/4;q=sqr(t+C(0,2))+B(1)/4;
 }
 C eval(const Mesh::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
double valreal(B v){
 double d=v.guess();require(abs(d)<4e8 && bound(v-realball(d))<realball(6e-8));return d;
}
ZD valreal(C v){return {valreal(v.real()),valreal(v.imag())};}
struct FastV{
 ZD b0,b1,b2,p,q;
 FastV(const V&v):b0(valreal(v.b0)),b1(valreal(v.b1)),b2(valreal(v.b2)),p(valreal(v.p)),q(valreal(v.q)){}
 ZD eval(const Quick::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
B logM(Fit&f,C z0,C z1,C t0,C t1,int N,bool real){
 C z=box(z0,z1),t=box(t0,t1);
 int m=f.m;
 C Z=1+sqr(z),D=1-2/Z,d1=4*z/sqr(Z),d2=4*(1-3*sqr(z))/(sqr(Z)*Z);
 C e=m*z+(sqr(z)-1)*t/2,W=D*e;
 C s1=m+z*t,s2=t,b1=d1*e+D*s1,b2=d2*e+2*d1*s1+D*s2;
 B Rz=norm(z1-z0)/8,Rt=norm(t1-t0)/4;
 B Xerr=Rz*2*PI()*bound(s2);
 const Quick& g=quick(m<18?645:m<48?530:m<120?445:393,N);B H=g.H;
 B ec=f.E[0],Er;
 if(real){
  B v=(chrom(z.real(),t.real(),m)-f.c0)/f.rc;
  require(bound(center(v))<1);
  ec=val(f.E,center(v));Er=radius(v)*deriv(f.E)+1;
 }else{
  C c=(1-1/Z)*m+z*D*t/2,u=(c-f.c0)/f.rc;
  B b=large(1,(bound(u-1)+bound(u+1))/2);
  B r=b+sqrt(large(0,sqr(b)-1));
  for(int j=int(f.E.size())-1;j>0;j--)Er=(Er+bound(f.E[j]))*r;
 }
 B ep=Er+Rz*(B(7)/2*bound(sqr(s1)+e*s2)+H*bound(b2*(e+C(0,2))+2*b1*s1+W*s2)+sqr(H)*bound(sqr(b1)+W*b2)/2)
  +Rt*norm((sqr(z)-1)/2)*(B(7)/4+bound(D)*H+norm(D)*sqr(H)/4);
 B eplus=Rz*bound(8*sqr(s1)+4*(2*e+t-C(0,2))*s2)+Rt*norm(sqr(z));
 vector<V> corners;
 for(C zz:{z0,z1})for(C tt:{t0,t1})corners.emplace_back(zz,tt,m,ec);
 V middle((z0+z1)/2,(t0+t1)/2,m,ec);
 vector<double>A(N+1),dv(N),delta(N),amin(N),V(N+1);
 FastV seed(middle);
 for(int j=0;j<N;j++){
  A[j]=sqrt(max(.002,abs(seed.eval(g.nodes[j]))+Er.guess()+1e-5*m*m));
  require(A[j]>.04&&A[j]<48000);
 }
 A[N]=A[0];
 double Xp=up(ep),Yp=up(eplus),Qp=up(Rt),R=0;
 for(int i=0;i<N;i++){
  double m=min(A[i],A[i+1]),b=abs(A[i+1]-A[i]);
  amin[i]=m;delta[i]=b;dv[i]=(b/g.lo)*(b/g.lo);
  const auto&t=g.nodes[i];
  R+=(Xp+Yp*t.p0+Qp*t.q0)/(2*m);
 }
 B maxG=-10000;
 for(const auto&t:corners){
  double M=up(bound(t.b1)*H+bound(t.b2)*(4*sqr(H)-2)),P=up(bound(t.p)),Q=up(bound(t.q)),uu=1;
  FastV pot(t);
  for(int j=0;j<N;j++){
   ZD tmp=A[j]*A[j]+pot.eval(g.nodes[j]);
   double a=abs(tmp.real())+3e-2,b=abs(tmp.imag())+3e-2;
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
 return upper(maxG+Xerr+log(2));
}
int order(Fit&f,Param z,Param t,bool space,B rho,B prec,int N){
 B M=-10000;int n=space?(f.m>=110?20:12):20,m=space?10:(f.m>=110?8:4);
 int d=f.m>=26?2:1; int nx=(space?n:m)*d,ny=(space?m:n)*d;
 for(int i=0;i<nx;i++)for(int j=0;j<ny;j++){
  C a=z.pt(i,nx,space?rho:B()),b=z.pt(i+1,nx,space?rho:B());
  C c=t.pt(j,ny,space?B():rho),d=t.pt(j+1,ny,space?B():rho);
  M=large(M,logM(f,a,b,c,d,N,false));
 }
 require(arb_is_finite(M.x)&&M<1000);
 int k=max(1,2+int(((M+log(4*rho/((rho-1)*prec)))/log(rho)).guess()));
 require(log(4*rho/((rho-1)*prec))+M<k*log(rho));return k;
}
