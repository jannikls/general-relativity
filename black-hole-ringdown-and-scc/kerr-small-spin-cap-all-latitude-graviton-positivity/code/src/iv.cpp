#include "../src2/budget.hpp"
// Real-ray propagation. Mode 1 tightens the initial data and both integral kernels.
#include "base.hpp"
A bin(double d){A x;arb_set_d(x.a,d);return x;}
A big(Z x){return up(ab(x));}
struct pairB{A u,v;};
struct answer{A s,d;};
answer calc(int i,int j,A x,bool improved){
 A p0=q(i,2),p1=q(i+1,2),p=hull(p0,p1),be=hull(j-6,j-5),t=hull(-q(3,2),q(3,2));
 const A c=q(102,100),c1=q(199,100),tiny=improved?pow(A(10),-8):A(0),d8=q(81,10);
 Z w=Z(1,1)/sqrt(A(2));
 pairB F{improved?A(2):q(101,100),improved?q(1,100):q(13,100000)};
 pairB D{improved?A(100):A(155),improved?A(10):q(3,100)};
 A ln=err(A(0),up(ab(be))*q(112,10000));
 vector<A> G{x};double l0=arf_get_d(arb_midref(x.a),ARF_RND_NEAR);
 while(l0<100){
   double step=improved?0.008*l0:l0<20?min(0.5,max(0.01,l0*0.004)):l0<50?0.02:0.01;
   l0=min(100.,l0+step);G.push_back(bin(l0));
 }
 for(int n=int(G.size())-1;n>0;n--){
   A l=G[n-1],h=G[n],r=hull(l,h),dx=h-l;
   Z z=w*r,P=t+p*z+z*z,P1=p+2*z,v=z*P1/P;
   Z zs=3*v/2+I*be*z/P,z2s1=3*(2*z*z/P-v*v)/2-I*be*z*z*P1/(P*P);
   A V=big((zs*zs+z2s1-zs)/z)+tiny,rate=up((3*v+2*I*be*z/P-1+I*P).re()/r)+tiny;
   A gr=up(exp(rate*dx)),g=hi(1,gr),L=g*dx,K=L*dx;
   if(improved && rate< -q(1,100000)){
     L=up((1-exp(rate*dx))/(-rate));K=up((exp(rate*dx)-1-rate*dx)/sq(rate));
   }
   auto step=[&](pairB&u,A src){
     A den=1-K*V/l;check(0<den,"outer step");
     A m=up((u.u+L*u.v+K*src/l)/den),dv=up(g*u.v+L*(V*m+src)/l);
     A end=up(gr*u.v+L*(V*m+src)/l);
     u={improved?m:up(u.u+dx*dv),end};return pairB{m,dv};
   };
   auto f=step(F,0);
   A a=big(zs);
   A src=c*(h/c1*((2*a+c+big(P))*f.v+V*f.u)+h*(a+1)*f.v+big(zs-(zs*zs+z2s1)/2)*f.u);
   step(D,src);ln=ln+be*(w/P).im()*dx;
 }
 Z z=w*x,P=t+p*z+z*z;A a=big(P),cs=up(a*sqrt(a)*exp(ln)),sg=big(3*(p+2*z)/P/2+I*be/P);
 pairB S{up(cs*F.u),up(cs*(sg*F.u+F.v)/x)};
 pairB d{up(cs*(d8*F.u+D.u)),up(cs*(sg*(d8*F.u+D.u)+d8*F.v+D.v)/x)};
 int N=improved?256:128;
 for(int k=N;k>0;k--){
   A h=x*k/N,l=x*(k-1)/N,dx=h-l;z=w*hull(l,h);A Q=big(be-3*I*p/2-3*I*z)+tiny,Pm=big(t+p*z+z*z);
   A ex=up(exp((sq(h)-sq(l))/2+p1*dx/sqrt(A(2))+tiny*dx));
   A decay=up(exp((sq(l)-sq(h))/2-p0*dx/sqrt(A(2))+tiny*dx));
   auto step=[&](pairB&u,A src){
     A a=ex*h*u.v,b=k>1?h*ex*dx/sq(l):ex,A1=a*dx,B1=b*dx;
     if(improved){
       A E=up(exp(tiny*dx));a=E*h*u.v;b=E*dx/h;
       A1=E*(sq(h)-sq(l))*u.v/2;B1=E*sq(dx)/(2*h);
     }
     A den=1-B1*Q;if(!(0<den))throw 1;
     A m=up((u.u+A1+B1*src)/den),dv=up(a+b*(Q*m+src));
     u={m,k==1?A(0):up(decay*u.v+dx*(Q*m+src)*(improved?exp(tiny*dx)/(h*l):1/sq(l)))};
     return pairB{m,dv};
   };
   auto s=step(S,0);
   step(d,c*(h/c1*((c+Pm)*s.v+Q*s.u)+h*s.v));
 }
 return {S.u,d.u};
}
int main(int argc,char**argv){
 init(argc,argv);int mode=argc>3?atoi(argv[3]):0;int n=argc>4?atoi(argv[4]):320;
 vector<answer> res(n);
 parallel(n,[&](int k){
   answer best{0,0};int i=k/20,j=k%20;
   for(int r:{6,5}){
     if(mode==0 && r==5 && argc>5) continue;
     try {answer u=calc(i,j,q(r,2),mode);if(best.d<1||u.d<best.d)best=u;}catch(int){}
   }
   check(0<best.d && arb_is_finite(best.d.a),"cell");res[k]=best;
 });
 A top=0;int worst=0;
 for(int k=0;k<n;k++){
   printf("%d %d ",k/20,k%20-6);res[k].s.print(10);printf(" ");res[k].d.print(13);puts("");
   check(res[k].d<A(ci[k%20]),"I4 ceiling");
   if(top<res[k].d){top=res[k].d;worst=k;}
 }
 printf("improved %d cells %d worst %d C <= ",mode,n,worst);top.print(16);puts("");
}
