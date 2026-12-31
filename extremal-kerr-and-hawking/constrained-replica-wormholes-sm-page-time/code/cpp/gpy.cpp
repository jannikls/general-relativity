#include "common.hpp"
#include <algorithm>
using Vec = std::array<R,5>;
Vec prod(const Vec& a,const Vec& b){
  Vec c{};
  for(int i=0;i<5;i++)for(int j=0;j+i<5;j++)c[i+j]=c[i+j]+a[i]*b[j];
  return c;
}
struct Data{R y,dy;};
// P Y'' + T Y' + U Y = 0, on r=c+h*x. Regular series at the bolt.
Data step(R c,R h,R k,Data start,bool bolt){
  require(h>0,"step length");
  Vec r{c,h}, rm{c-1,h}, d{4*c-3,4*h};
  Vec dd=prod(d,d);
  Vec P=prod(prod(r,rm),dd),T=prod({h*(2*c-1),2*h*h},dd);
  Vec U=prod(prod(r,r),dd);
  for(auto &a:U)a=-k*h*h*a;
  U[0]=U[0]+6*h*h;
  int e=bolt?1:0;
  if(bolt)require(arb_is_zero(P[0].v)&&arb_equal(P[1].v,T[0].v),"indicial");
  require(P[e]>0,"principal");
  const int N=180;
  R bound=0;
  for(int j=1;j<=6-e;++j){
    R a;
    if(j+e<=4)a=a+abs(P[j+e]);
    if(j+e>=1&&j+e-1<=3)a=a+abs(T[j+e-1])/N;
    if(j+e>=2)a=a+abs(U[j+e-2])/(N*N);
    bound=bound+(1<<j)*a;
  }
  require(bound<P[e],"geometric majorant");
  std::array<R,N+1> a;
  a[0]=start.y;
  a[1]=h*start.dy;
  for(int n=2-e;n<=N;++n){
    R s;
    for(int j=1;j<=std::min(n,6-e);++j){
      int m=n-j;R f;
      if(j+e<=4)f=f+m*(m-1)*P[j+e];
      if(j+e>=1&&j+e-1<=3)f=f+m*T[j+e-1];
      if(j+e>=2)f=f+U[j+e-2];
      s=s+f*a[m];
    }
    a[n]=-s/((n*(n-1+e))*P[e]);
  }
  R b=0,y=0,dy=0;
  for(int j=0;j<6;++j)b=top(b,abs(a[N-j])/(1<<j));
  for(int j=N;j>=0;--j){y=y+a[j];dy=dy+j*a[j];}
  return {inflate(y,b),inflate(dy,(N+2)*b)/h};
}
Data shoot(R k){
  require(k>frac(76,100)&&k<frac(78,100),"parameter");
  Data s{1,0};
  R c=1;
  int count=0;
  while(c<40){
    R h=frac(1,64);
    if(count){
      h=frac(1,2);
      while(16*h>c-1)h=h/2;
      h=bot(h,40-c);
    }
    s=step(c,h,k,s,count==0);
    c=c+h;
    require(++count<300 && arb_is_exact(c.v),"mesh");
  }
  require(arb_equal_si(c.v,40),"end of mesh");
  return s;
}
int main(int argc,char **argv){
  require(argc==2,"bits");
  precision=std::stoi(argv[1]);require(precision==256||precision==512,"precision");
  flint_set_num_threads(1);
  // Secant supplies only a guess. Two fresh, outward evaluations prove the bracket.
  R x("0.767"),y("0.768"),a=shoot(x).y,b=shoot(y).y;
  for(int j=0;j<10;++j){
    R t=mid(y-mid(b)*(y-x)/mid(b-a));
    x=y;a=b;y=t;b=shoot(t).y;
    if(abs(b)<R("1e-18"))break;
  }
  R scale("1e27"),q;
  arb_floor(q.v,(y*scale).v,precision);
  require(arb_is_exact(q.v),"guess close to integer");
  R lo=(q-1)/scale,hi=(q+2)/scale;
  Data low=shoot(lo),high=shoot(hi);
  record("k_low",lo);record("k_high",hi);
  record("y_low",low.y);record("dy_low",low.dy);
  record("y_high",high.y);record("dy_high",high.dy);
  require(low.y<0&&high.y>0&&high.dy>0&&hi-lo<R("4e-27"),"spectral bracket");
  require(hi*1600>6/sq(R(157)),"tail sign");
  record("lambda_GM2",hull(-hi/4,-lo/4));
  flint_cleanup();
}
