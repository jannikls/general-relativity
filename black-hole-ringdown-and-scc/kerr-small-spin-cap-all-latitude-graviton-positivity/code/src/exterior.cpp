// Separate C++ check of the four deductions, in rational trial parameters.
// No binary64 optimiser. All sixteen trial switch heights on every u strip.
#include "base.hpp"
A V,hh,xi,trans0,sl,rate,eps,eps1,reserve;
A cheaper(A x,A y){A w;arb_min(w.a,x.a,y.a,prec);return up(w);}
A thermal(A t){return t/(exp(2*pi()*t)-1);}
A density(A E,A u,A s,A r,A lam=0,A eta=1,bool adverse=false){
 A H=adverse?2*s*lam*r*sl:A(0);check(H<1,"heat validity");
 A z=(8*sqrt(A(2))*s*sqrt(s)*r+2*sqrt(2*s)*lam*u+pow(A(10),-5))*(1+eps);
 A w=z/sqrt(1-H),mod=1+2*log(A(2))*(exp(sq(w)/4)*(1+sqrt(pi())*w)/(1-H)-1);
 A result=sl*2*cosh(8*s*u)*exp(s*E)*mod/s;
 if(0<lam){
  check(lam<20&&q(1,10000)<s&&s<1&&0<eta&&eta<1,"tilt domain");
  result=result*exp(sq(lam)*(1+eps)/(4*s*eta)+q(5,10000))/sqrt(1-eta);
 }
 return up(result);
}
A shell(A a,A b,A m,A ratio,A lat,A rate0,bool extended,int count){
 A acc=0;
 for(int k=0;k<count;k++){
  A m1=m*ratio,E=m1*sqrt(m1),U=b;
  if(extended){
   A p;arb_root_ui(p.a,((E+2)/q(571,10000)).a,3,prec);
   U=xi*hi(24,p);
  }
  A hot=(q(44,100)*m+hh)*(1+eps1)*exp(-rate0*m);
  acc=acc+hot*V*(pow(U,3)-pow(a,3))/3*density(E,U,1/E,sqrt(U/lat));
  m=m1;
 }
 check((count==120?2000:1000000)<m,"remainder");
 return up(acc+reserve);
}
A fixed(A U,A lat,A M,A R){return shell(0,U,M,q(105,100),lat,R,false,260);}
A small(A cutoff,A u,A root,A hot,A vol){return V*pow(vol,3)/3*hot*density(cutoff,u,1/cutoff,root);}
A strip(A lo,A hi0){
 A r=sqrt(hi0/trans0),weight=V*(pow(hi0,3)-pow(lo,3))/3,dist=sq(lo)/(2*r);
 A best=0;
 for(int m:{20,22,24,26,28,30,34,38,44,52,60,80,110,150,200,300}){
  A E=m*sqrt(A(m)),t=thermal(sq(lo)/2)*weight*density(E,hi0,1/E,r);
  A high=shell(lo,hi0,m,q(104,100),trans0,rate,false,120),lowSide=0;
  for(int n:{1,2,3,4,6,9})for(int e:{80,88}){
   A eta=q(e,100),s=q(n,10)/hi0,lam=dist/(2*(1/(4*eta*s)+2*s*sq(hi0)));
   A val=up(hh*weight*exp(-lam*dist)*density(E,hi0,s,r,lam,eta));
   lowSide=0<lowSide?cheaper(val,lowSide):val;
  }
  A val=up(t+high+lowSide);
  best=m==20?val:cheaper(val,best);
 }
 return best;
}
void show(const char* label,A val){printf("%s ",label);val.print(19);puts("");}
int main(int argc,char**argv){
 init(argc,argv);setbuf(stdout,nullptr);
 V=1/(4*sq(pi()));hh=1/(2*pi());xi=q(36,10);trans0=q(356,100);
 sl=q(1002,1000);eps=pow(A(10),-8);eps1=sq(q(1,1000));reserve=pow(A(10),-30);
 rate=q(65894,100000);
 A E=55*sqrt(A(55)),p=q(1,50),u=q(1,200);
 A direct=small(E,xi*p,sqrt(p),hh,p)+small(E,24*xi,sqrt(A(24)),thermal(4),24);
 for(int j=24;j<120;j++){
  A h=j+1;
  direct=direct+V*sq(h)*thermal(q(11,1000)*sq(A(j)))*density(pow(h,3),xi*h,1/pow(h,3),sqrt(h));
 }
 direct=direct+reserve+shell(0,0,55,q(105,100),xi,rate,true,260);
 A tr=small(E,u,sqrt(u/trans0),hh,u)+small(E,12,sqrt(12/trans0),thermal(4),12)+fixed(12,trans0,55,rate);
 A off=0;
 for(int n:{10,12,14})for(int k:{8,10,12})for(int e:{80,85}){
  A eta=q(e,100),s=q(n,1000),lam=q(k,10),cost=0;
  for(int i=1;i<=24;i++){
   A h=q(i,2),r=sqrt(h/trans0),w=V*(pow(h,3)-pow(q(i-1,2),3))/3;
   cost=cost+hh*w*exp(-60*lam)*(density(E,h,s,r,lam,eta)+density(E,h,s,r,lam,eta,true));
  }
  off=0<off?cheaper(off,cost):up(cost);
 }
 vector<A> strips(64);parallel(64,[&](int i){strips[i]=strip(12+q(i,4),12+q(i+1,4));});
 A t5=eps1;for(auto&item:strips)t5=t5+item;
 tr=tr+off+t5;
 A x=q(1,10),price=small(20*sqrt(A(20)),x,sqrt(x/100),hh,x)+fixed(x,100,20,rate);
 A W=pow(A(10),6),bl=q(101,100000);
 A common=pow(A(10),-24)*V*hh*10*(64*pow(W,3)/3+1000*W)+pow(A(10),-7);
 common=common+small(28,bl,q(1,100),hh,bl)+fixed(bl,1,q(92,10),q(669,10000));
 A midcost=tr+3*eps1,far=midcost+price;direct=direct+3*eps1;
 show("T5",t5);show("strip",price);show("common",common);show("direct",direct);show("mid",midcost);show("far",far);
 check(common<3*eps1&&direct<70*eps1&&midcost<1250*eps1&&far<2000*eps1,"charge");
 puts("PASS all 64 strips, each 16 switches and 120 shells per switch");
}
