#include "ball.hpp"
// Independent real-potential master equation in tortoise coordinate.
// Y=(psi,psi_dot/w); P Y'=[[0,A],[B,0]]Y.
using Poly=array<R,7>;
V cc(const V&y){return {conj(y[0]),conj(y[1])};}
struct Potential{
 R q,w,L,J,K,d,rp,rm;
 Potential(int Q,int s,int l,R omega):q(sq(rat(Q,100))),w(omega),L(l*(l+1)),J(2*(1-s*s)),K(s==0?-2*q:R(0)),d(sqrt(1-q)),rp(1+d),rm(1-d){CHECK(Q==0||s<=1);}
 array<Poly,3> system(R x,R h){
  Poly P{0,0,0,0,q,-2,1},A{0,0,0,0,0,0,w},B{q*K,q*J-2*K,q*L-2*J+K,J-2*L,L};
  for(int i=0;i<7;i++)B[i]=B[i]/w-A[i];
  for(auto a:{&P,&A,&B}){
   auto&t=*a;
   for(int j=0;j<6;j++)for(int i=5;i>=j;--i)t[i]=t[i]+x*t[i+1];
   R m=a==&P?R(1):h;
   for(int i=0;i<7;i++){t[i]=t[i]*m;m=m*h;}
  }
  return {P,A,B};
 }
 // Frobenius or ordinary Taylor transfer. All tails via backward window.
 V step(R x,R h,V y,int side){
  auto sys=system(x,h);auto&P=sys[0];auto&A=sys[1];auto&B=sys[2];
  bool reg=side==0;int t=reg?0:1;R scale=P[t];CHECK(up(scale)>0);
  for(auto&poly:sys)for(auto&a:poly)a=a/scale;
  R mu=reg?R(0):w*sq(x)/(side*2*d); // outgoing
  constexpr int N=104;
  R ratio=rat(9,10),test=0,ca,cb;
  // At n>=N+1 the normalized inverse on the LHS has infinity norm <=
  // (1+2|mu|/n)/n. In previous columns |n-i+i mu|/n <= 1+|mu|/n.
  R eps=up(mu)/(N+1);
  for(int j=1;j<=7;j++){
   int k=j+t-1;R tmp; if(k<=6){ca=ca+up(A[k])/((N+1)*pw(ratio,j));cb=cb+up(B[k])/((N+1)*pw(ratio,j));}
   if(k+1<=6)tmp=tmp+up(P[k+1])*(1+eps);
   test=test+tmp/pw(ratio,j);
  }
  R scale2=reg?sqrt(cb/ca):R(1);
  test=test+mx(ca*scale2,cb/scale2);
  if(!((1+2*eps)*test<1))cerr<<x.str()<<" "<<h.str()<<" "<<test.str()<<" "<<side<<endl;CHECK((1+2*eps)*test<1);
  Z u(0,mu);
  array<V,8> c;c[0]=y;V sum=y;
  for(int n=1;n<=N;n++){
   Z a,b;
   for(int j=1;j<=min(n,7);j++){
    auto&z=c[(n-j)%8];int k=j+t-1;
    if(k<=6){acb_addmul_arb(a.v,z[1].v,A[k].v,prec);acb_addmul_arb(b.v,z[0].v,B[k].v,prec);}
    if(k+1<=6){
     if(reg){
      R v=P[k+1]*(n-j);
      acb_submul_arb(a.v,z[0].v,v.v,prec);acb_submul_arb(b.v,z[1].v,v.v,prec);
     }else{
      Z v=P[k+1]*(u+n-j);
      acb_submul(a.v,z[0].v,v.v,prec);acb_submul(b.v,z[1].v,v.v,prec);
     }
    }
   }
   V&f=c[n%8];
   if(reg){acb_div_ui(f[0].v,a.v,n,prec);acb_div_ui(f[1].v,b.v,n,prec);}
   else{Z dn=n*(n+2*u);f={((n+u)*a+mu*b)/dn,((n+u)*b-mu*a)/dn};}
   sum[0]=sum[0]+f[0];sum[1]=sum[1]+f[1];
  }
  R cap;
  for(int j=0;j<7;j++){auto&z=c[(N-j)%8];cap=mx(cap,mx(up(z[0]),up(z[1])/scale2)*pw(ratio,j));}
  Z ph=reg?Z(1):exp(u*log(sqrt(sq(h))));
  return {ph*err(sum[0],9*cap),ph*err(sum[1],9*cap*scale2)};
 }
 V horizon(int side,R h){
  return step(side>0?rp:rm,h,{Z(1),Z(0,1)},side);
 }
 V travel(R a,R b,V y){
  int sign=(b-a).dbl()>0?1:-1;
  for(int i=0;i<600;i++){
   double x=a.dbl(),h=min({.075*abs(x-rp.dbl()),.075*abs(x-rm.dbl()),4./w.dbl(),x*.075});
   bool last=abs((a-b).dbl())<=h;
   R next;
   if(last)next=b;else arb_set_d(next.v,x+sign*h);
   V e=step(a,next-a,{Z(1),Z(0)},0),g=step(a,next-a,{Z(0),Z(1)},0);y={e[0]*y[0]+g[0]*y[1],e[1]*y[0]+g[1]*y[1]};
   if(last)return y;
   a=next;
  }
  throw runtime_error("step cap");
 }
 // Jost expansion exp(i w r*) b(r), b=sum b_n/r^n.
 // (f b')'+2iw b'-U b = 0. Retain the polynomial defect explicitly.
 V infinity(R x){
  Z iw(0,w);constexpr int N=80;array<Z,N+4> a;
  a[0]=1;Z S=1,T=0;R residual=0;
  for(int n=0;n<=N+2;n++){
   Z v=(n*(n+1)-L)*a[n];
   if(n>=1)v=v+(-2*(n-1)*(n+1)-J)*a[n-1]/x;
   if(n>=2)v=v+(q*(n-2)*(n+1)-K)*a[n-2]/sq(x);
   if(n<N){
    a[n+1]=v/(2*iw*(n+1)*x);S=S+a[n+1];T=T-(n+1)*a[n+1];
   }else residual=residual+up(v)/((n+1)*x);
  }
  R loss=exp((L+up(J)/(2*x)+up(K)/(3*sq(x)))/(x*w))*residual/w;
  CHECK(loss<dec("1e-27"));
  return {err(S,loss),err(Z(0,1)*S+(1-2/x+q/sq(x))*T/(x*w),loss)};
 }
 pair<R,R> solve(bool rn){
  R h=d/10,x=60/w+4;if((L+6)*h>16*w)h=16*w/(L+6);
  V f=horizon(1,h),y=travel(x,rp+h,infinity(x));
  Z den=det(cc(f),y),rho=det(y,f)/den;
  R gamma=4/norm2(den);
  CHECK(arb_contains_si((gamma+norm2(rho)).v,1));
  if(!rn)return {gamma,0};
  R hm=rm.dbl()<d.dbl()?rm/48:d/48;
  V z=travel(rp-h,rm+hm,horizon(1,-h)),b=horizon(-1,hm);
  Z ai=det(cc(z),b)/Z(0,2),ao=det(z,b)/Z(0,2);
  CHECK(arb_contains_si((norm2(ai)-norm2(ao)).v,1));
  R X=pi()*w*sq(rp)/d,Y=pi()*w*sq(rm)/d;
  return {gamma,w/2*(norm2(ai)*(norm2(rho)*coth(X)+gamma)+norm2(ao)*coth(X)+2*(ai*rho*conj(ao)).re()/sinh(X)-coth(Y))};
 }
};
int main(int argc,char**argv){
 CHECK(argc>=2);prec=atoi(argv[1]);cout<<"FLINT "<<FLINT_VERSION<<" precision "<<prec<<endl;
 for(int Q:{50,80,95,0})for(int s=0;s<=(Q?1:2);s++)for(int i:{0,1,2})for(int iw:Q?vector<int>{35,11,80}:vector<int>{5,21,40,90}){
  int l=s+(Q&&i==2?3:i);
  if(argc>2&&(Q!=atoi(argv[2])||s!=atoi(argv[3])||l!=atoi(argv[4])||iw!=atoi(argv[5])))continue;
  auto p=Potential(Q,s,l,rat(iw,100)).solve(Q!=0);
  string lab=to_string(Q)+"_"+to_string(s)+"_"+to_string(l)+"_"+to_string(iw);
  record("gamma_"+lab,p.first);if(Q)record("ev_"+lab,p.second);
  CHECK(p.first>0&&p.first<1&&rad(p.first)<p.first*dec("1e-16"));
  if(Q)CHECK(rad(p.second)<dec("1e-17"));
 }
}
