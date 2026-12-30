#pragma once
#include "angular.hpp"
// y=r-1, cone at mu*y=68. The positive-power Frobenius series
// need only determine a projective angle, never a small determinant.
B scatter(B m,B sigma){
 B z=68,Y=z/m,u=sq(m);
 need(sigma>0&&sigma<1&&m>0&&m<3,"series range");
 C a(rat(-5,2),sigma),prev=0,t=1,F=1,D=a;
 int N=bits==256?440:550;
 for(int k=1;k<N;k++){
  C q=a+k;
  C w=(C(2*m*z)*(q+2)*t+C(sq(z))*(q+4)*prev)/(q*C(k)*C(k,2*sigma));
  F=F+w;D=D+q*w;prev=t;t=w;
 }
 B E=norm1(prev)+norm1(t);
 C rot(cos(sigma*log(Y)),sin(sigma*log(Y)));
 auto endpoint=[&](B p){
   C v=rot*(D+C(p*z)*F);
   B err=8*N*E;
   return arg({wide(v.im,err),wide(v.re,err)});
 };
 B delta=hull(endpoint(rat(1,2)),endpoint(2));
 need(rad(delta)<B("1e-49"),"far phase "+delta.out());
 return delta;
}
struct Phase{
 B m,v,s,d,t;
 Phase(const Angular&A,B x):m(x),v(A.nu(x)),s(sqrt(v-sq(m)-rat(1,4))),d(scatter(m,s)),
 t(logarg(0,-2*s)-logarg(rat(5,2),-s)-logarg(rat(1,2),-s)){
  need(rad(t)+rad(s)<B("1e-55"),"gamma precision");
 }
 B eps(int n){return exp(-(n*pi()+d+t)/s)/2;}
 B slope(const Angular&A){
  // Hellmann-Feynman second derivative bound via gap 1/8 at the center.
  need(v>rat(1,4)&&m<rat(5,2),"slope domain");
  B inc=rat(1,8);
  need(A.pivot(m,v-inc,A.loss(m)).a<0,"gap inertia");
  B h=pow2(-bits/2+12);
  B dv=wide((A.nu(m+h)-A.nu(m-h))/(2*h),4000*h);
  C a(rat(-5,2),s);B u=sq(m);
  auto P=[&](C q){return q*((q-a)*(q-C(a.re,-s)));};
  auto U=[&](C q){return C(2*u)*(q+2);};
  auto V=[&](C q){return C(u)*(q+4);};
  auto T=[](C q){return q*(q-1)*(q-2);};
  C c1=U(a+1)/P(a+1),c2=(U(a+2)*c1+V(a+2))/P(a+2);
  C bm2=T(a)/P(a-2),bm1=(T(a+1)*c1+U(a-1)*bm2)/P(a-1);
  C da=(T(a+2)*c2+U(a)*bm1+V(a)*bm2+a*C(m*dv/2))/(a*(2*a+5));
  need(arb_contains_zero(da.re.x)&&da.im<0,"exponent");
  return da.im*pi()/sq(s);
 }
 void show(const Angular&A,string id){
  B k=slope(A);
  cout<<"PHASE "<<id<<" "<<s.out()<<" "<<d.out()<<" "<<t.out()<<" "<<k.out(27)<<endl;
  B R=B("1476.625")/B("1.616255e-35");
  B cutoff=2*pi()/(sq(R)-2*pi());
  int count=0;
  while(eps(count)>cutoff){count++;need(count<100,"cutoff");}
  need(eps(count)<cutoff,"ambiguous count");
  cout<<"COUNT "<<id<<" "<<count<<" "<<(eps(count-1)/cutoff).out(10)<<" "<<(eps(count)/cutoff).out(10)<<endl;
  B sum=0;
  for(int j=1;j<=3;j++){
   sum=sum+atan(2*s/(2*j-1));
   B shift=logarg(rat(1,2),-s)-logarg(rat(1,2)+j,-s);
   need(magb(shift-sum)<B("1e-50"),"Matsubara recurrence");
   B r=exp(-sum/s),e=eps(1);
   cout<<"PAIR "<<id<<" "<<j<<" "<<r.out(20)<<" "<<(r*(1+e)/(1+r*e)).out(20)<<endl;
  }
 }
};
