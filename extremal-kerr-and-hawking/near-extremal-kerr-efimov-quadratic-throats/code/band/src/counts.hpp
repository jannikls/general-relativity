#pragma once
#include "angular.hpp"
// Analytic continuation through zeros of A using the differentiated equation.
// Triple = f, x f', x^2 f''. Local Taylor coordinate (x_new-x)/x.
namespace counts {
using V=array<R,3>;
struct Step {
 R a,b,c,q;
 bool hor;
 Step(R x,R e,R u,R d,bool h):a(1-sq(e/x)),b(-2*u*x*(1+x)),
    c(6+d-u*x*(2+x)),q(-u*sq(x)),hor(h){}
 V go(V y,R t)const{
   const int N=176;
   R rho=rat(5,2)*t;
   // For n>=N use (n-1)(n-2) >= n^2(1-2/N)^2 in ordinary steps.
   R w=(1+rat(5,N)+ab(c)/(N*N))*rho+
       (1+rat(4,N))*(ab(b)+rho*ab(q))*sq(rho)/(N*N);
   if(hor)check(w<2,"horizon induction");
   else check((2*(1+rat(2,N))+w)*rho<a*sq(1-rat(2,N)),"transport induction");
   array<R,N> f;
   f[0]=y[0];f[1]=y[1];f[2]=y[2]/2;
   for(int k=hor?2:3;k<N;k++){
    int j=hor?k:k-1;
    R num=-(j-1)*((j-1)*(j+4)+c)*f[j-1]-(j+1)*b*f[j-2];
    if(j>=3)num=num-(j+3)*q*f[j-3];
    if(!hor)num=num-2*j*(j-1)*(j+2)*f[j];
    f[k]=num/(hor?R(2*k*(k-1)*(k+2)):a*(k*(k-1)*(k-2)));
   }
   R err=0,F=0,D=0,H=0;
   for(int k=N-1;k>=0;k--){
    H=H*t+2*D;D=D*t+F;F=F*t+f[k];
    if(k>=N-4){R p;arb_pow_ui(p.v,t.v,k,prec);err=err+ab(f[k])*p;}
   }
   return {pad(F,2*err),(1+t)*pad(D,3*N*err/t),sq(1+t)*pad(H,4*N*N*err/sq(t))};
 }
 V encode(V y)const{return {y[0],y[1]+rat(5,2)*y[0],a*y[2]+6*y[1]+c*y[0]};}
 V decode(V y)const{
  R w=y[1]-rat(5,2)*y[0];
  return {y[0],w,(y[2]-6*w-c*y[0])/a};
 }
};
int test(R mu,R e){
 R u=sq(mu),v=mu*sqrt(1-sq(e)),d=rat(1,4)-eigen(v,169)-u*sq(e);
 R A=d*(d+2)+6*u*sq(e)-4*u*d*e+2*u*(2*u-2-d)*sq(e)+4*sq(u)*sq(e)*e+sq(u)*sq(sq(e));
 R Ap=4*u*(-d+(2*u-2-d)*e+3*u*sq(e)+u*sq(e)*e);
 check(A.pos(),"horizon A");
 Step h(e,e,u,d,true);
 V y=h.go({A,-(h.c*A-4*e*Ap)/6,0},rat(1,2));
 R x=e*rat(3,2);
 y=Step(x,e,u,d,false).encode(y);
 while(x*mu<R(25)){
  R t=x<2*e?rat(1,12):rat(1,8);
  Step a(x,e,u,d,false);x=x*(1+t);
  Step b(x,e,u,d,false);
  V z{};
  for(int j=0;j<3;j++){
    V unit{};unit[j]=1;
    V col=b.encode(a.go(a.decode(unit),t));
    for(int i=0;i<3;i++)z[i]=z[i]+col[i]*y[j];
  }
  y=z;
 }
 check(x*mu>24,"cone");
 R value=y[1]+(hull(rat(1,2),2)*mu*x-rat(5,2))*y[0];
 check(value.neg()||value.pos(),"inconclusive transport "+mu.str()+" "+value.str());
 return value.pos()?1:-1;
}
void run(){
 vector<pair<int,vector<int>>> anchors={
 {2,{35,241}},{3,{35,100,208,241}},{4,{35,60,120,190,224,241}},
 {6,{35,44,62,125,198,219,234,241}},
 {8,{35,40,47,63,97,133,170,200,220,231,237,241}}};
 for(auto &row:anchors){
  int sign=-1;
  cout<<"SCAN 1e-"<<row.first<<" ";
  for(int i:row.second){
   int result=test(rat(i,100),R("1e-"+to_string(row.first)));
   cout<<i<<(result>0?"+ ":"- ")<<flush;
   check(result==sign,"anchor "+to_string(i));sign=-sign;
  }
  cout<<"lower "<<row.second.size()-1<<endl;
 }
}
}
