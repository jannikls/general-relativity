#include "ceiling.hpp"
#include <set>
set<pair<int,int>> modes;
B geometric(B x,B ratio){require(x>0 && ratio>0 && ratio<1);return x/(1-ratio);}
void job(Row r,ostream &out){
 int a=r[0],b=r[1],M=3401;
 B pi=PI(),L=840,one=1;
 Kerr lo(B(a)/1000000),hi(B(b)/1000000);
 B J=1/(8*sqr(pi)*hi.r),f=J/sqr(lo.h);
 B A=B(8)/25,beta=B(2)/5;
 require(hi.u<B(301)/100 && hi.h<B(9) && lo.h>3);
 require(1-8/sqr(L)-4*A/L-8*sqr(A)>sqr(beta)&&beta*L>5);
 B logBase=hi.d*A/2+beta*(1+log(hi.d*A/(4*beta)));
 B t1=geometric(3*L*f*200*powi((1+A)*L,4)*A*L*2*hi.h/pi*(1+8*pi*L/lo.h)*sqrt(B(10))*exp(L*logBase),
     exp(logBase)*powi(1+1/L,7));
 B delta=2*pi*(A-hi.u/14)/hi.h;
 require(delta*L>2*pi&&2*pi/hi.h>5/L);
 B t2=geometric(3*L*f*400*powi((4+A)*L,5)*exp(-delta*L)/(2*pi/hi.h-5/L),
     exp(-delta)*powi(1+1/L,6));
 B t3=2*sqr(L)*J*400*powi(5*L+126,4)*14*exp(-28*pi)/5;
 B t4,T=B(16)/5;
 for(auto [m,l]:modes){
  int sides=m<=9?1:2;
  T=B(m>=165&&m==l?275:290)/100;
  t4=t4+sides*J*ceilingG(l,m,m+hi.u*T)*2*T*exp(-2*pi*T)/(2*pi-6/T);
 }
 B t5,t6;
 auto group=[&](B m,B t){
  return 13*300*sqr(m)*4*t*J*exp(-2*pi*t)/(2*pi-3/t);
 };
 for(int m=8;m<M;m++)t5=t5+group(m,B(m==8?255:m<=10?290:m<=12?350:m<16?420:m<38?480:m<1170?530:620)/100);
 t6=geometric(group(M,B(62)/10),exp(-B(124)/10*pi/M)*powi(one+one/M,5));
 B total=t1+t2+t3+t4+t5+t6;
 out<<total.str(17);
 for(B t:{t1,t2,t3,t4,t5,t6})out<<" "<<t.str(12);
}
int main(int,char**v){
 ifstream in(string("data/")+v[3]+".inc");require(in.good());
 int m,l;
 while(in>>m>>l)modes.emplace(m,l);
 return parallel(v,v[3],job);
}
