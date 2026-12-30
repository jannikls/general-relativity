#pragma once
#include "law.hpp"
using Vec=array<B,3>;
using Mat=array<Vec,3>;
Vec mv(const Mat&M,const Vec&v){
 Vec w;
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)w[i]=w[i]+v[j]*M[j][i];
 return w;
}
Mat mult(const Mat&M,const Mat&N){return {mv(M,N[0]),mv(M,N[1]),mv(M,N[2])};}
struct Step{
 B a,b,c,q,A,J1,J2,m;
 Step(B u,B d,B y,B e2,B w,B sigma):a(1-w),b(-2*u*y*(1+y)),c(6+d+b+u*sq(y)),q(-u*sq(y)),m(sigma){
  B r1=-4*u*d*y,r2=2*u*(2*u-2-d)*sq(y),r3=4*sq(u)*sq(y)*y,r4=sq(q);
  A=d*(d+2)+6*u*e2+r1+r2+r3+r4;
  J1=r1+2*r2+3*r3+4*r4;J2=2*r2+6*r3+12*r4;
 }
 Vec init(B slope){
  need(A>0,"boundary A");
  return {1,(slope+rat(5,2))/m,(a*J1*slope+4*J1-a*J2)/A};
 }
 Vec move(Vec v,B t,bool hz,int N){
  B r=2*magb(t),M=magb(c)+128+magb(b)*r+magb(q)*sq(r);
  B lim=hz?r*(1+rat(5,N)+M/(N*N)):
     2*r*(1+rat(3,N))+sq(r)*(1+rat(6,N-1)+M/(N*(N-1)));
  need(lim<(hz?B(2):a)&&(2*magb(b)*r+4*magb(q)*sq(r))<128*N,"radial induction "+lim.out());
  // coefficients include t^n. D is the logarithmic derivative times f.
  B f0=v[0],g0=v[2],f1=(v[1]*m-rat(5,2)*f0)*t;
  B F=f0,D=0,G=g0,tail=0;
  B f[5],g[5];f[0]=f0;g[0]=g0;
  B t2=sq(t),bt=b*t,qt=q*t2,adj=hz?t/2:t2/a;
  for(int n=1;n<N;n++){
   int i=n%5,l=(n-1)%5,h=(n+3)%5;
   g[i]=(-2*bt*f[l]-4*qt*f[h])/n;
   if(!hz&&n==1)f[i]=f1;
   else{
    int j=n-(hz?1:2),k=j%5;
    B rhs=g[k]-(c+j*(j+5))*f[k]-bt*f[(j+4)%5]-qt*f[(j+3)%5];
    if(!hz)rhs=rhs-2*(n*n-1)*f[l]/t;
    f[i]=rhs*adj/(hz?n*(n+2):n*(n-1));
   }
   F=F+f[i];D=D+n*f[i];G=G+g[i];
   if(n>=N-4)tail=tail+magb(f[i])+magb(g[i])/128;
  }
  F=wide(F,tail);D=wide(D,(N+1)*tail);G=wide(G,128*tail);
  return {F,((1+t)*D/t+rat(5,2)*F)/m,G};
 }
 Mat matrix(B t,int N){
   Mat M;
   for(int j=0;j<3;j++){Vec u;u[j]=1;M[j]=move(u,t,false,N);}
   return M;
 }
};
B shoot(const Angular&op,B m,B e){
 B u=sq(m),e2=sq(e),d=op.nu(m*sqrt(1-e2))-u;
 need(d>rat(1,4)&&d<rat(5,4)&&e>0&&e<B("0.011"),"shoot range");
 B s=sqrt(d-rat(1,4));
 Step H(u,d,e,e2,1,s);
 int N=bits==256?131:235;
 Vec reg=H.move(H.init(0),rat(1,2),true,2*N);
 B y=68/m,stop=e*rat(3,2);
 Step outer(u,d,y,e2,e2/sq(y),s);
 vector<Mat> stack;
 int n=0;
 while(stop<y){
   B next=y*(y>3*e?rat(27,32):rat(29,32));
   if(!(stop<next))next=stop;
   B t=next/y-1;
   need(t<0,"step");
   Step loc(u,d,y,e2,e2/sq(y),s);
   Mat W=loc.matrix(t,N);
   n++;
   for(int k=n;k%2==0;k/=2){W=mult(W,stack.back());stack.pop_back();}
   stack.push_back(W);
   y=next;
 }
 Mat W=stack.back();stack.pop_back();
 while(!stack.empty()){W=mult(W,stack.back());stack.pop_back();}
 auto residual=[&](B p){
  Vec dec=mv(W,outer.init(-68*p));
  return (reg[0]*dec[1]-reg[1]*dec[0])/sqrt((sq(reg[0])+sq(reg[1]))*(sq(dec[0])+sq(dec[1])));
 };
 return hull(residual(rat(1,2)),residual(2));
}
