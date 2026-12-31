#include "ball.hpp"
#include <thread>
#include <atomic>
// x=sqrt(1-2/r), P=dx/dr*, D=V/P. Works also for a Dirac partner.
using A=array<R,6>;
struct Wave {
 R w;int k,s;
 A p{0,rat(1,4),0,rat(-1,2),0,rat(1,4)},d;
 Wave(int sp,int index,R omega):w(omega),k(index),s(sp){
  if(s==1)d={rat(k,2),k*k,rat(-3*k,2)};
  else {int j=1-(s/2)*(s/2);d={0,k*(k+1)+j,0,-j};}
 }
 A shift(A a,R x,R h){
  for(int j=0;j<5;j++)for(int i=4;i>=j;--i)a[i]=a[i]+x*a[i+1];
  R q=1;for(auto&r:a){r=r*q;q=q*h;}return a;
 }
 V outgoing(R h){
  // t=1-x. (P b_t)' - 2 i w b_t - D b=0 after extracting e^{iwr*}.
  auto P=shift(p,1,-1),D=shift(d,1,-1);
  constexpr int N=80;
  array<Z,N+6> b;b[0]=1;Z S=1,T=0,iw(0,w);R res;
  for(int n=0;n<=N+3;n++){
   Z v=0;
   for(int j=0;j<=min(n,3);j++)v=v+b[n-j]*((n+1)*(n-j)*P[j+2]-D[j])*pw(h,j);
   if(n<N){b[n+1]=h*v/(2*iw*(n+1));S=S+b[n+1];T=T+(n+1)*b[n+1];}
   else res=res+up(v)*h/(n+1);
  }
  R M=0;for(auto&a:d)M=M+up(a);
  R loss=exp(M*h/w)*res/w;
  CHECK(loss<dec("1e-27"));
  return {err(S,loss),err(iw*S-(1-h)*sq(1-sq(1-h))/4*(T/h),loss*w)};
 }
 V regular(R x,R h,V state,bool first){
  // P a''+(P'-2iw)a'-D a=0, in variable t=(x-x0)/h.
  A P=shift(p,x,h),D=shift(d,x,h);
  int t=first?1:0;
  R z=P[t];for(auto&f:P)f=f/z;for(auto&f:D)f=f*sq(h)/z;
  R omega=2*w*h/z;
  constexpr int N=84;
  R q=rat(9,10),r=first?R(N+1):R(N),mu=first?R(0):up(omega)/(N+1)/q;
  for(int j=1;j<=5;j++){
   if(j+t<=5)mu=mu+up(P[j+t])/pw(q,j);
   if(j+t>=2)mu=mu+up(D[j+t-2])/(r*(N+1)*pw(q,j));
  }
  if(!(mu<1))cerr<<x.str()<<" "<<h.str()<<" "<<w.str()<<" "<<mu.str()<<endl;
  CHECK(mu<1);
  auto solve=[&](int basis){
   array<Z,6> c;c[basis]=1;
   Z sum=1,T=basis;
   for(int n=2-t;n<=N;n++){
    Z f=0;int b=n-1+t;
    if(!first){acb_mul_arb(f.v,c[(n-1)%6].v,omega.v,prec);acb_mul_onei(f.v,f.v);acb_mul_si(f.v,f.v,b,prec);}
    for(int j=1;j<=min(n,5);j++){
     R v;
     if(j+t<=5)arb_mul_si(v.v,P[j+t].v,b*(n-j),prec);
     if(j+t>=2)arb_sub(v.v,v.v,D[j+t-2].v,prec);
     acb_submul_arb(f.v,c[(n-j)%6].v,v.v,prec);
    }
    Z&u=c[n%6];
    if(first)u=f/Z(n*b,-omega*n);else acb_div_ui(u.v,f.v,n*b,prec);
    acb_add(sum.v,sum.v,u.v,prec);acb_addmul_ui(T.v,u.v,n,prec);
   }
   R cap;for(int j=0;j<5;j++)cap=mx(cap,up(c[(N-j)%6])*pw(q,j));
   return V{err(sum,9*cap),err(T,(9*N+90)*cap)/h};
  };
  V u=solve(0);if(first)return u;
  V v=solve(1);return {u[0]*state[0]+v[0]*(h*state[1]),u[1]*state[0]+v[1]*(h*state[1])};
 }
 R gamma(){
  R x=rat(1,3),t=w/65,y=1-t;
  V z=regular(0,x,{},true);
  for(int i=0;i<200;i++){
   R h=(1-x)*rat(4,25); if((1-x).dbl()<w.dbl()/24)h=h/2;bool last=(y-x).dbl()<=h.dbl();
   R next=last?y:mid(x+h);
   z=regular(x,next-x,z,false);x=next;
   if(last)break;
  }
  CHECK(arb_equal(x.v,y.v));
  Z iw(0,w);V f{z[0],x*sq(1-sq(x))/4*z[1]-iw*z[0]};
  V g=outgoing(t);R gm=4*sq(w)/norm2(det(f,g));
  CHECK(gm>0&&rad(gm)<dec("1e-14")*gm);
  return gm;
 }
};
int main(int argc,char**argv){
 CHECK(argc>=2);prec=atoi(argv[1]);cout<<"FLINT "<<FLINT_VERSION<<" precision "<<prec<<endl;
 if(argc==5){record("gamma",Wave(atoi(argv[2]),atoi(argv[3]),dec(argv[4])).gamma());return 0;}
 int n=argc>2?atoi(argv[2]):18;
 int threads=argc>3?atoi(argv[3]):7;
 int edges[]={0,3,8,15,25,35,50,70,100,140,200};
 vector<R> omega,wt;
 for(int i=0;i<10;i++)for(int j=0;j<n;j++){
  R x,v;arb_hypgeom_legendre_p_ui_root(x.v,v.v,n,j,prec);
  R h=rat(edges[i+1]-edges[i],200);
  omega.push_back(rat(edges[i],100)+h*(1+x));wt.push_back(h*v);
 }
 for(int s:{1,2,4}){
  int nl=8,nw=omega.size();vector<R> z(nl*nw);atomic<int> ctr(0);
  auto work=[&](){
   for(;;){
    int i=ctr++;if(i>=nw*nl)break;int j=i%nw,k=i/nw+(s==4?2:1);
    R w=omega[j];R g=Wave(s,k,w).gamma();
    z[i]=g*wt[j]*(2*k+(s==1?0:1))*w/(pi()*(exp(8*pi()*w)+(s==1?1:-1)));
   }
   flint_cleanup();
  };
  vector<thread> pool;for(int i=0;i<threads;i++)pool.emplace_back(work);
  for(auto&u:pool)u.join();
  R total;
  for(int i=0;i<nl;i++){
   R sub;for(int j=0;j<nw;j++)sub=sub+z[i*nw+j];
   total=total+sub;record("bin_"+to_string(s)+"_"+to_string(i),sub);
  }
  record("lum_"+to_string(s),total);
 }
}
