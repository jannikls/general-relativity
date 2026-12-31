#include "ceiling.hpp"
B verticalCell(Kerr& k,int l,int m,B lo,B hi){
 B d=k.d,w=hull(lo,hi),a=k.a,c=a*hi;
 B E=l*(l+1)-4*c-sqr(c),sigma=(2*w-a*m)/d;
 B X=PI()*(2*k.t*hi-m*a)/d;
 if(!(lo>0&&hi*d<10))return 1;
 B L=log(23/(upper(d)*hi)),z=w*d*exp(L)/2;
 if(!(z>9))return 1;
 B R=1/cosh(L);
 B low=E+B(1)/4-8*sqr(hi)-B(15)/4*sqr(R)-2*hi*d*exp(-L)-4*bound(sigma)*R;
 if(!(low> -3))return 1;
 int N=180;
 B step=L/N,V[2],P[2];
 for(int j=0;j<2;j++){
  int s=j?2:-2;
  // use the lower endpoint of v(z) and of its inward slope ratio
  V[j]=lower(exp(-z-6/z-(s+B(1)/2)*log(z)));
  P[j]=V[j]*lower(z+s+B(1)/2-6/z);
 }
 // If the initial value is replaced by a smaller one, the initial
 // logarithmic derivative, not just the derivative, must be bounded.
 if(!(V[0]>0&&V[1]>0))return 1;
 B r=exp(step),y=exp(L);
 for(int i=0;i<N;i++){
  B e=hull(y/r,y);y=y/r;
  B Cc=(e+1/e)/2,Sh=(e-1/e)/2,H=(sqr(e)-1)/(sqr(e)+1);
  B u=E+B(1)/4+sqr(w)*(sqr(a)-4-4*sqr(H)+sqr(d*Cc))+(sqr(sigma)-B(15)/4)/sqr(Cc);
  B v=4*(w*d*Sh+sigma*H/Cc);
  for(int j=0;j<2;j++){
   B U=lower(j?u+v:u-v);
   B x=sqrt(absolute(U)),b=x*step;
   B co,si;
   if(U>0){co=cosh(b);si=sinh(b)/x;}
   else if(U<0){if(!(b<2))return 1;co=cosball(b);si=sinball(b)/x;}
   else{co=1;si=step;}
   B f=V[j],p=P[j];
   V[j]=co*f+si*p;P[j]=U*si*f+co*p;
   if(!(V[j]>0))return 1;
  }
 }
 B M=exp(PI()*sigma)*(P[0]*V[1]+P[1]*V[0])/2;
 if(!(M>1))return 1;
 return upper(small(B(1),expm1(2*X)/(exp(2*X)+lower(M))));
}
// Fixed |t| cells for m>0; x=omega/kappa otherwise.
B panel(Kerr& k,int l,int m,B x,B y,int sign,bool ray){
 B A=sign==1?x:-y,H=sign==1?y:-x;
 B lo,hi;
 if(m<=0){
  B shift=-m*k.u/k.h;
  lo=large(0,lower(k.h*x));hi=upper(k.h*y);
  x=large(0,lower(x+shift));y=upper(y+shift);
 }else{
  lo=large(0,lower(m*k.u+k.h*A));hi=upper(m*k.u+k.h*H);
  if(hi<lower(m*k.o))return 0;
  lo=large(lo,lower(m*k.o));
 }
 B c=upper(k.a*hi),G=ceilingG(l,m,c);
 B T=PI()*x;
 B thermal=x>0?x/expm1(2*T):1/(2*PI());
 B cost=thermal;
 B b2=sqr(l+B(1)/2)-8-4*c-(15+sqr(k.a))*sqr(hi)/2;
 if(b2>B(25)/4&&hi>0){
  B b=sqrt(lower(b2));
  B pre=sqrt(1-4/sqr(b))*(2*b-3)*(2*b-1)/((2*b+3)*(2*b+1));
  B M=lower(pre*exp(lower(PI()*(2*lo-m*k.a)/k.d-hi*k.d+2*b*(log(4*b/(hi*k.d))-1))));
  if(M>1){
   B t=1/(1+M),U=x>0?x/sinh(T):1/PI();
   cost=small(cost,t*y*coth(PI()*y)+sqrt(t)*U);
   if(m<=0)cost=small(cost,thermal*expm1(2*PI()*(2*k.t*hi-m*k.a)/k.d)/(M+1));
  }
 }
 if(ray&&cost>decimal("1e-11")&&!(x>2)){
  cost=small(cost,thermal*verticalCell(k,l,m,lo,hi));
 }
 return upper(G*cost/(8*sqr(PI())*k.r));
}
B piece(Kerr&k,int l,int m,B x,B y,int side,int n,bool ray=false){
 B cost;
 for(int i=0;i<n;i++)cost=cost+panel(k,l,m,x+(y-x)*i/n,x+(y-x)*(i+1)/n,side,ray);
 return upper(cost*(y-x)/n);
}
B adaptive(Kerr&k,int l,int m,B x,B y,int side,int depth){
 B cost=panel(k,l,m,x,y,side,false)*(y-x);
 if(!depth||cost<decimal("1e-12"))return cost;
 return adaptive(k,l,m,x,(x+y)/2,side,depth-1)+adaptive(k,l,m,(x+y)/2,y,side,depth-1);
}
