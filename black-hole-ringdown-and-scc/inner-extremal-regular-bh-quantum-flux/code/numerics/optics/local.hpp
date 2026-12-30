#include "balls.hpp"
// Direct affine propagation of R_xx + (2m)^2 x^(-2p) R = 0.
// Expand on a disk in the relative step s=1-x/X, never in the Bessel phase.
Ball shoot(int m,Ball z){
 const int N=88;
 Ball X=4, end=root(2/z,m), q=4*m*m, R=1, D=0,t=1;
 for(int k=1;k<=38;k++){
  t=-t*q/(pow(X,2*m)*(2*m*k)*(2*m*k+1));
  R=R+t;D=D-t*(2*m*k)/X;
 }
 R=widen(R,t);D=widen(D,t*(2*m*39)/X);
 Ball r=Ball(1)/(4*(m+1));
 vector<Ball> bin(N+1);bin[0]=1;
 for(int j=1;j<=N;j++)bin[j]=bin[j-1]*(2*m+1+j)/j;
 for(int iter=0;;iter++){
  must(iter<600,"steps");
  bool last=(X-end)/X<r/8;
  Ball X1=last?end:mid(X*(1-r/9)),h=(X-X1)/X;
  must(0<h && h<r/8,"disk");
  Ball src=q/pow(X,2*m);
  // Cauchy bound for BOTH R and dR/ds using infinity norm
  Ball norm=1+src/pow(1-r,2*m+2);
  Ball err=(abs(R)+X*abs(D))*exp(r*norm)/pow(Ball(8),N);
  vector<Ball> a(N+2);a[0]=R;a[1]=-X*D;
  for(int n=0;n<N;n++){
   Ball f;
   for(int j=0;j<=n;j++)arb_addmul(f.x,bin[j].x,a[n-j].x,bits);
   a[n+2]=-src*f/((n+1)*(n+2));
  }
  Ball y=0,d=0;
  for(int j=N;j>=0;j--){y=y*h+a[j];d=d*h+(j+1)*a[j+1];}
  R=widen(y,err);D=-widen(d,err)/X;
  if(last)return R;
  X=X1;
 }
}
Ball bessel(Ball nu,Ball z){
 Ball J;arb_hypgeom_bessel_j(J.x,nu.x,z.x,bits);return J;
}
void clock_test(int p){
 int m=p-1;
 Ball nu=Ball(1)/(2*m),a=2,b=Ball(13)/4;
 must(0<bessel(nu,a)&&bessel(nu,b)<0,"bracket");
 // Lower polynomial for the sign of J_(nu+1) on [0,13/4].
 Ball w=sq(b/2),u=nu+2;
 must(0<1-w/u+sq(w)/(2*u*(u+1))-pow(w,3)/(6*u*(u+1)*(u+2)),"first");
 for(int n=0;n<170;n++){
  Ball c=(a+b)/2,J=bessel(nu,c);
  if(J<0)b=c;else {must(0<J,"sign");a=c;}
 }
 Ball j=hull(a,b);
 if(p==2)must(meets(j,pi()),"pi");
 Ball l=mid(j)-dec("1e-36"),h=mid(j)+dec("1e-36");
 Ball y=shoot(m,l),v=shoot(m,h);
 must(0<y && v<0,"affine signs");
 Ball G=Ball(5)/3,C=Ball(7)/11;
 for(Ball c:{dec("1e-24"),Ball(1)/3,Ball(7),dec("1e24")}){
  Ball q=16*pi()*G*C/sq(c);
  Ball x=root(sqrt(q)/(m*j),m),time=2/(m*c*pow(x,m));
  must(meets(time,j/(2*sqrt(pi()*G*C))) && rad(time)<dec("1e-47"),"clock");
 }
 cout<<"ROOT "<<bits<<" "<<p<<" "<<box(j,46)<<" "<<box(j/(2*sqrt(pi())),45)<<" "<<box(l,40)<<" "<<box(h,40)<<" "<<box(y,50)<<" "<<box(v,50)<<endl;
}
void free_fall(int p){
 // Nonconstant subleading jet and three nonzero tensor components.
 Ball c=Ball(7)/3,d=Ball(-2)/5,C=Ball(11)/13,E=Ball(-7)/5,x=dec("1e-22");
 Ball f=-c*pow(x,p)*(1+d*x),fp=-c*pow(x,p-1)*(p+(p+1)*d*x);
 Ball fpp=-c*pow(x,p-2)*(p*(p-1)+p*(p+1)*d*x);
 // Integrate the first correction, enclose quadratic remainder by convexity.
 Ball e=abs(E), tau=x/e-c*pow(x,p+1)*(1/(Ball(p+1))+d*x/(p+2))/(2*pow(e,3));
 tau=tau+hull(0,3*x*sq(c*pow(x,p))/(8*pow(e,5)));
 Ball W=sqrt(sq(E)-f), U=1/(E-W),V=(E-W)/f;
 Ball rho=5*sq(U)+2*x*U*V+(C+x)*sq(V);
 Ball law=pow(tau,2*p)*rho*sq(c)*pow(e,2*p-2)/(4*C);
 Ball poly=(2*f*fpp-sq(fp))/(48*pi()*sq(f));
 Ball weak=sq(x)*poly, expected=Ball(p*(p-2))/(48*pi());
 must(abs(law-1)<dec("1e-20")&&abs(weak-expected)<dec("1e-20"),"law");
 must(abs(1/(e+W)-1/(2*e))<dec("1e-42"),"positive energy");
 if(p==2)must(abs(x*poly-d/(12*pi()))<dec("1e-21"),"double pole cancellation");
 cout<<"LAW "<<bits<<" "<<p<<" "<<box(law,30)<<" "<<box(weak,30)<<" "<<box(p==2?x*poly:expected,30)<<endl;
}
