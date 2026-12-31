// Independent diagnostic, no FLINT or upstream sources. z=1/r, dz/dx=-h.
// For exp(-iwx)y, (h y')'+2iw y'=(L-bz+H z^2)y. Use the other sign at z=0.
#include <quadmath.h>
#include <algorithm>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <iostream>
using R=__float128;
using Z=std::complex<R>;
using namespace std;
R pi=acosq(-1);
R sq(R a){return a*a;}
struct Data {Z y,v;}; // y and dy/dz
struct Mode{
 int l,t;R q,d,p,m,a,b,H,L,root,w;
 R h(R z){return z*z*(1-p*z)*(1-m*z);}
 R x(R z){R r=1/z;return r+(p*p*logq(fabsq(r-p))-m*m*logq(fabsq(r-m)))/(2*d);}
 Mode(R Q,int n,int k):l(n),t(k),q(Q*Q),d(sqrtq(1-q)),p(1+d),m(1-d),a(1/p),b(1/m),H(k?4*q:-2*q),L(n*(n+1)),root(k?3+(k==1?-1:1)*sqrtq(9+4*q*(L-2)):-2){}
 Data advance(R z,R dz,Data start,int singular,int order){
  R f[]={singular?0:h(z),2*z-6*z*z+4*q*z*z*z,1-6*z+6*q*z*z,4*q*z-2,q};
  R v[]={L-root*z+H*z*z,2*H*z-root,H};
  Z tw(0,(singular<0?-2:2)*w);
  Z c[130]={start.y,start.v};
  for(int n=singular?1:2;n<=order;n++){
   int i=n-(singular?1:2);
   Z s(0,0);
   for(int k=0;k<=min(2,i);k++)s+=v[k]*c[i-k];
   for(int k=singular?2:1;k<=min(i+1,4);k++)s-=f[k]*((i+1)*(i+2-k))*c[i+2-k];
   if(!singular)s-=tw*c[n-1]*R(n-1);
   c[n]=singular?s/(R(n)*(tw+f[1]*n)):s/(f[0]*(n-1)*n);
  }
  Z y=c[order],v1=0;
  for(int j=order-1;j>=0;j--){v1=v1*dz+y;y=y*dz+c[j];}
  return {y,v1};
 }
 Data propagate(R z,R end){
  int sg=1; Data st{1,0};
  for(int count=0;z!=end;count++){
   if(count>2000)abort();
   R cap=min(z,min(z==a?b-a:fabsq(z-a),z==b?b-a:fabsq(z-b)))*0.27Q;
   if(!sg)cap=min(cap,3*h(z)/w > 0?3*h(z)/w:3*fabsq(h(z))/w);
   R next=fabsq(end-z)<=cap?end:z+(end<z?-cap:cap);
   st=advance(z,next-z,st,sg,80);z=next;sg=0;
  }
  st.v*=-h(z);return st;
 }
 R calc(R freq,R& direct,R& mismatch,R& current){
  w=freq; Z tw(0,2*w);
  R mid=(a+b)/2, far=min(a/2,w/(52+2*l));
  Data o=advance(0,far,{1,0},-1,86);o.v*=-h(far);
  auto u=propagate(a,mid),v=propagate(b,mid),k=propagate(a,far);
  auto phase=[&](R z){R ang=2*w*x(z);return Z(cosq(ang),sinq(ang));};
  Z A=(u.v*v.y-u.y*v.v)/tw/phase(mid);
  Z B=u.y*conj(v.y)+(u.y*conj(v.v)-u.v*conj(v.y))/tw;
  Z W=k.y*(o.v+tw*o.y)-k.v*o.y;
  Z refl=-phase(far)*(conj(k.y)*o.v-conj(k.v)*o.y)/W;
  R trans=4*w*w/norm(W);
  R X=pi*p*p*w/d,Y=pi*m*m*w/d;
  R scale=w*(2*l+1)/((t?4:8)*sq(pi*m));
  R ans=scale*trans*(norm(A)-1/expm1q(2*Y));
  direct=scale*(norm(refl*B+expq(X)*conj(A))/expm1q(2*X)-1/expm1q(2*Y));
  mismatch=max(mismatch,fabsq(ans-direct));
  current=max(current,max(fabsq(1+norm(A)-norm(B)),fabsq(1-trans-norm(refl))));
  return ans;
 }
};
void put(R v){char b[100];quadmath_snprintf(b,sizeof b,"%.31Qe",v);cout<<" "<<b;}
int main(int argc,char**argv){
 int n=atoi(argv[1]);R nodes[128],weights[128];
 for(int i=0;i<n;i++){
  R x=cosq(pi*(i+0.75Q)/(n+0.5Q)),d=0;
  for(int k=0;k<12;k++){
   R a=1,b=x;
   for(int j=2;j<=n;j++){R c=((2*j-1)*x*b-(j-1)*a)/j;a=b;b=c;}
   d=n*(x*b-a)/(x*x-1);x-=b/d;
  }
  nodes[i]=x;weights[i]=2/((1-x*x)*d*d);
 }
 string q;int l,t,j;
 while(cin>>q>>l>>t>>j){
  Mode mode(strtoflt128(q.c_str(),nullptr),l,t);
  R sum=0,cross=0,delta=0,cons=0,left=ldexpq(1,j-10);
  for(int i=0;i<n;i++){
   R direct=0,wt=left*weights[i]/2;
   sum+=wt*mode.calc(left*(3+nodes[i])/2,direct,delta,cons);
   cross+=wt*direct;
  }
  cout<<q<<" "<<l<<" "<<t<<" "<<j<<" "<<n;
  put(sum);put(cross);put(delta);put(cons);cout<<endl;
 }
}
