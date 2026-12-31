// Tempered Wilson ensembles. Paired bridge estimates use exact stack translation averaging.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <mutex>
#include <random>
#include <thread>
#include <vector>
using namespace std;
struct Q{
 double a=1,b=0,c=0,d=0;
 Q operator~()const{return {a,-b,-c,-d};}
 Q operator*(Q y) const {return {a*y.a-b*y.b-c*y.c-d*y.d,a*y.b+b*y.a+c*y.d-d*y.c,a*y.c-b*y.d+c*y.a+d*y.b,a*y.d+b*y.c-c*y.b+d*y.a};}
 Q operator*(double x)const{return {a*x,b*x,c*x,d*x};}
 Q operator+(Q x)const{return {a+x.a,b+x.b,c+x.c,d+x.d};}
 double sq()const{return a*a+b*b+c*c+d*d;}
 double higgs()const{return 2*(b*b+c*c+2*d*d);}
};
struct RNG{
 mt19937_64 gen; normal_distribution<double> gauss;
 double u(){return (double(gen()>>11)+.5)*0x1p-53;}
 double g(){return gauss(gen);}
 Q hb(Q staple,double beta){
  double r=sqrt(staple.sq()),k=beta*r;
  if(k<1.){
   for(;;){Q q{g(),g(),g(),g()}; q=q*(1/sqrt(q.sq())); if(log(u())<beta*((q*staple).a-r))return q;}
  }
  double s,x,y;
  do{x=g();s=(.5*x*x-log(u()))/k;y=u();}while(y*y>1-s*.5);
  double z=2*u()-1,phi=u()*(2*M_PI),rad=sqrt(s*(2-s)),xy=rad*sqrt(1-z*z);
  return Q{1-s,xy*cos(phi),xy*sin(phi),rad*z}*((~staple)*(1/r));
 }
};
constexpr double beta=2.4,kap=8;
struct Box{
 int n,V; vector<array<int,4>> up,dn; vector<array<int,4>> coord;
 Box(int N):n(N),V(n*n*n*n),up(V),dn(V),coord(V){
  for(int x=0;x<V;x++){int stride=1;for(int i=0;i<4;i++,stride*=n){
   int k=coord[x][i]=(x/stride)%n;
   up[x][i]=x+stride*(k==n-1?1-n:1);dn[x][i]=x+stride*(k==0?n-1:-1);
  }}
 }
 double sign(int x,int a,int b,double t)const{
  if(a>b)swap(a,b);
  if(a==0&&b==1&&x%(n*n)==0)return t;
  if(a==2&&b==3&&x/(n*n)==n*n-1)return -1;
  return 1;
 }
};
using Field=vector<array<Q,4>>;
struct Replica{
 Field f; vector<double> stack;
 Replica(const Box& box,int mode):f(box.V), stack(box.n*box.n){
  if(mode==0)for(int x=0;x<box.V;x++){
   if(box.coord[x][2]==box.n-1)f[x][2]={0,1,0,0};
   if(box.coord[x][3]==box.n-1)f[x][3]={0,0,1,0};
  }
 }
 void sums(const Box&B){
  fill(stack.begin(),stack.end(),0.);
  for(int x=0;x<B.V;x++){
   double a=(f[x][0]*f[B.up[x][0]][1]*(~f[B.up[x][1]][0])*(~f[x][1])).a;
   stack[x%stack.size()]+=x%stack.size()?-a:a; // negative of signed final plaquette sum
  }
 }
 double logw(double t)const{
  double m=*max_element(stack.begin(),stack.end()),c=beta*(1+t),s=0;
  for(double x:stack)s+=exp(c*(x-m));
  return m*c+log(s);
 }
 void shift(const Box&B,double t,RNG&r){
  double m=*max_element(stack.begin(),stack.end()),c=beta*(1+t);
  double s=0; for(double x:stack)s+=exp(c*(x-m));
  double goal=s*r.u(); int j=0;
  for(;j<int(stack.size())-1;j++) if((goal-=exp(c*(stack[j]-m)))<=0)break;
  if(!j)return;
  // move the negative twist from (0,0) to (a,b), then translate back
  int n=B.n,a=j%n,b=j/n;
  Field g(B.V);
  for(int x=0;x<B.V;x++){
   int u=x%n,v=x/n%n;
   if(v==0&&u>0&&u<=a) f[x][1]=f[x][1]*-1;
   if(u==a&&v>0&&v<=b) f[x][0]=f[x][0]*-1;
   g[x-u-v*n+(u+n-a)%n+n*((v+n-b)%n)]=f[x];
  }
  f.swap(g);sums(B);
 }
 template<int mode> void sweep(const Box&B,double t,RNG&r){
  for(int x=0;x<B.V;x++)for(int a=0;a<4;a++){
   Q st{0,0,0,0}; int z=B.up[x][a];
   for(int b=0;b<4;b++)if(a!=b){
    int y=B.dn[x][b];
    if constexpr(mode==1){
     st.a+=B.sign(x,a,b,t)*f[z][b].a*f[B.up[x][b]][a].a*f[x][b].a+
      B.sign(y,a,b,t)*f[B.up[y][a]][b].a*f[y][a].a*f[y][b].a;
    }else{
     st=st+(f[z][b]*(~f[B.up[x][b]][a])*(~f[x][b]))*B.sign(x,a,b,t)
       +((~f[B.up[y][a]][b])*(~f[y][a])*f[y][b])*B.sign(y,a,b,t);
    }
   }
   Q &q=f[x][a];
   if constexpr(mode==0)q=r.hb(st,beta);
   else{
    if constexpr(mode==2){
     double d=.123;Q p{1,d*r.g(),d*r.g(),d*r.g()}; p=p*q;p=p*(1/sqrt(p.sq()));
     if(log(r.u())<beta*((p*st).a-(q*st).a-kap*(p.higgs()-q.higgs())))q=p;
    }
    if(r.u()*(1+exp(2*beta*(q*st).a))<1)q=q*-1;
   }
  }
  sums(B); shift(B,t,r);
 }
};
mutex out; atomic<int> tasks{0};
void simulate(int job,int burn,int samples,int bins){
 int n=8-2*((job/3)%4),mode=job%3,rep=job/12;
 Box B(n);
 uint64_t seed=9200401+3517*job; RNG r{mt19937_64(seed),{}};
 vector<Replica> R(bins+1,Replica(B,mode));
 vector<double> plus(bins),minus(bins),obs(bins+1);
 auto t=[&](int i){return 1.-2.*i/bins;};
 int attempts=0,passed=0;
 for(int k=-burn;k<samples;k++){
  for(int i=0;i<=bins;i++){
   if(mode==0)R[i].sweep<0>(B,t(i),r);
   if(mode==1)R[i].sweep<1>(B,t(i),r);
   if(mode==2)R[i].sweep<2>(B,t(i),r);
   if(k>=0){
    double a=R[i].logw(t(i));
    if(i<bins)plus[i]+=exp(.5*(R[i].logw(t(i+1))-a));
    if(i>0)minus[i-1]+=exp(.5*(R[i].logw(t(i-1))-a));
    obs[i]+=R[i].stack[0];
   }
  }
  for(int i=k&1;i<bins;i+=2){
   attempts++; if(log(r.u())<beta*(t(i)-t(i+1))*(R[i+1].stack[0]-R[i].stack[0])){
    swap(R[i],R[i+1]);passed++;
   }
  }
 }
 double F=0; for(int i=0;i<bins;i++)F+=log(minus[i]/plus[i]);
 lock_guard<mutex> lk(out);
 cout<<setprecision(13)<<mode<<" "<<n<<" "<<rep<<" "<<seed<<" "<<F<<" "<<double(passed)/attempts;
 for(int i=0;i<bins;i++)cout<<" "<<plus[i]/samples<<" "<<minus[i]/samples;
 for(double s:obs)cout<<" "<<s/samples;
 cout<<endl;
}
int main(int argc,char**argv){
 if(argc!=5)return 2;
 int reps=atoi(argv[1]),burn=atoi(argv[2]),samples=atoi(argv[3]),bins=atoi(argv[4]);
 vector<thread> threads;
 for(int i=0;i<3;i++)threads.emplace_back([&](){int j;while((j=tasks++)<12*reps)simulate(j,burn,samples,bins);});
 for(auto &th:threads)th.join();
}
