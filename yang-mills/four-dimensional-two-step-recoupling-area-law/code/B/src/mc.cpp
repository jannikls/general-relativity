// Wilson thermodynamic integration. One Markov chain per task. No OpenMP.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <random>
#include <thread>
#include <vector>
using namespace std;
using C=complex<double>;
using U=uint64_t;
struct RNG{
 U a,b,c,d;
 static U rot(U x,int n){return (x<<n)|(x>>(64-n));}
 RNG(U seed){mt19937_64 g(seed);a=g();b=g();c=g();d=g();}
 double u(){U v=rot(b*5,7)*9,t=b<<17;c^=a;d^=b;b^=c;a^=d;c^=t;d=rot(d,45);return ((v>>12)+0.5)*0x1p-52;}
 double angle(){return (u()-.5)*6.283185307179586;}
 C phase(){double x=angle();return {cos(x),sin(x)};}
};
struct Q{C a=1,b=0;}; // [[a,b],[-conj b,conj a]]
Q dag(Q x){return {conj(x.a),-x.b};}
Q operator*(Q x,Q y){return {x.a*y.a-x.b*conj(y.b),x.a*y.b+x.b*conj(y.a)};}
Q operator+(Q x,Q y){return {x.a+y.a,x.b+y.b};}
Q unit(Q x){double h=1/sqrt(norm(x.a)+norm(x.b));return {x.a*h,x.b*h};}
double tr(Q x){return real(x.a);}
C dag(C x){return conj(x);}
C unit(C x){return x/abs(x);}
double tr(C x){return real(x);}
struct M{ C a[3][3]{}; M(double x=1){for(int i=0;i<3;i++)a[i][i]=x;} };
M dag(const M& x){M y(0);for(int i=0;i<3;i++)for(int j=0;j<3;j++)y.a[i][j]=conj(x.a[j][i]);return y;}
M operator*(const M& x,const M& y){
 M z(0);for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)z.a[i][j]+=x.a[i][k]*y.a[k][j];return z;}
M operator+(M x,const M& y){for(int i=0;i<3;i++)for(int j=0;j<3;j++)x.a[i][j]+=y.a[i][j];return x;}
double tr(const M& x){return (real(x.a[0][0])+real(x.a[1][1])+real(x.a[2][2]))/3;}
M unit(M x){
 auto a=x.a[0],b=x.a[1],c=x.a[2];auto normalize=[](C* v){double r=1/sqrt(norm(v[0])+norm(v[1])+norm(v[2]));for(int i=0;i<3;i++)v[i]*=r;};
 normalize(a);C s=0;for(int i=0;i<3;i++)s+=conj(a[i])*b[i];for(int i=0;i<3;i++)b[i]-=s*a[i];normalize(b);
 for(int i=0;i<3;i++)c[i]=conj(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);return x;
}
void rows(M& x,int i,int j,Q q){for(int k=0;k<3;k++){C a=x.a[i][k],b=x.a[j][k];x.a[i][k]=q.a*a+q.b*b;x.a[j][k]=conj(q.a)*b-conj(q.b)*a;}}
Q rot(RNG& g,double x){double z=2*g.u()-1,r=sqrt(max(0.,1-x*x));return {C(x,r*z),g.phase()*(r*sqrt(1-z*z))};}
Q heat(RNG& g,double b){ // density sqrt(1-x*x)*exp(b*x)
 double l=expm1(-2*b),x,v;
 do{x=b<1e-12?2*g.u()-1:1+log1p(l*g.u())/b;v=g.u();}while(v*v>1-x*x);
 return rot(g,x);
}
Q start(Q,RNG&g){return heat(g,0);}
C start(C,RNG&g){return g.phase();}
M start(M,RNG&g){M m;for(int k=0;k<9;k++)rows(m,k%3,(k+1)%3,heat(g,0));return m;}
Q draw(Q,Q s,double b,RNG& g){double r=sqrt(norm(s.a)+norm(s.b));return r<1e-14?heat(g,0):heat(g,b*r)*dag(unit(s));}
C draw(C,C s,double b,RNG& g){double r=abs(s);C v;do{v=g.phase();}while(g.u()>exp(b*r*(real(v)-1)));return r<1e-14?v:v*conj(s)/r;}
M draw(M x,const M& s,double b,RNG& g){
 M w=x*s;
 for(int i=0;i<3;i++){int j=(i+1)%3;
 Q h{w.a[i][i]+conj(w.a[j][j]),w.a[i][j]-conj(w.a[j][i])};
 Q v=draw(Q(),h,b/3,g);rows(x,i,j,v);rows(w,i,j,v);}
 return x;
}
C prop(C x,int,RNG&g){return g.phase()*x;}
Q prop(Q x,int,RNG&g){return rot(g,1-g.u())*x;}
M prop(M x,int k,RNG&g){int i=k%3;rows(x,i,(i+1)%3,rot(g,1-.6*g.u()));return x;}
struct Task{int N,d,L,t,ib,rep,therm,meas;U seed;};
template<class G> void run(Task task){
 auto [N,d,L,t,ib,rep,therm,meas,seed]=task;RNG g(seed);double beta=ib/10000.;
 int V=t;for(int i=1;i<d;i++)V*=L;
 vector<G> u(V*d);vector<array<array<int,3>,8>> paths(V*d);
 vector<int> cnt(V*d),other(V*d,-1);
 auto id=[=](int x,int i){return x*d+i;};
 vector<array<int,5>> plus(V),minus(V);
 for(int x=0;x<V;x++){int stride=1;for(int i=0;i<d;i++){int n=i?L:t;int a=(x/stride)%n;
 plus[x][i]=x+stride*(a==n-1?1-n:1);minus[x][i]=x+stride*(a==0?n-1:-1);stride*=n;}}
 for(int x=0;x<V;x++)for(int i=0;i<d;i++){
 int e=id(x,i),y=plus[x][i];if(rep%2)u[e]=start(G(),g);else if constexpr(is_same_v<G,C>)u[e]=1.;
 for(int j=0;j<d;j++)if(i!=j){
 if(t==1&&j==0){other[e]=id(y,0);continue;}
 paths[e][cnt[e]++]={id(y,j),id(plus[x][j],i),id(x,j)};
 paths[e][cnt[e]++]={id(minus[y][j],j),id(minus[x][j],i),id(minus[x][j],j)};
 }}
 double sm[2]={},sq[2]={};int side=d*(d-1)/2;
 for(int sweep=-therm;sweep<meas;sweep++){
 for(int e=0;e<V*d;e++){
 G a=G();if constexpr(is_same_v<G,Q>)a={0.,0.};else a=G(0.);
 for(int k=0;k<cnt[e];k+=2){
 auto [i,j,h]=paths[e][k];auto [i2,j2,h2]=paths[e][k+1];
 a=a+u[i]*dag(u[h]*u[j])+dag(u[j2]*u[i2])*u[h2];}
 if(other[e]<0)u[e]=draw(u[e],a,beta,g);
 else{
 auto score=[&](G r){return beta*(tr(r*a)+tr(r*u[other[e]]*dag(r)*dag(u[id(e/d,0)])));};
 double w=score(u[e]);for(int k=0;k<(N==3?6:3);k++){G r=prop(u[e],k,g);double v=score(r);if(g.u()<exp(v-w)){u[e]=r;w=v;}}
 }
 if(sweep%16==0)u[e]=unit(u[e]);
 }
 if(sweep>=0){double p=0;for(int x=0;x<V;x++)for(int i=0;i<d;i++)for(int j=i+1;j<d;j++){
 p+=tr((u[id(x,i)]*u[id(plus[x][i],j)])*dag(u[id(x,j)]*u[id(plus[x][j],i)]));}
 p/=V*side;int k=sweep>=meas/2;sm[k]+=p;sq[k]+=p*p;
 }}
 static_assert(sizeof(U)==8);printf("%d,%d,%d,%d,%d,%d,%d,%d,%llu,%.13g,%.13g,%.13g\n",N,d,L,t,ib,rep,therm,meas,(unsigned long long)seed,2*sm[0]/meas,2*sm[1]/meas,(sq[0]+sq[1])/meas);fflush(stdout);
}
int main(){
 {RNG g(18);for(int k=0;k<200;k++){
   M w=start(M(),g),y=w;Q v=start(Q(),g);int i=k%3,j=(i+1)%3;
   Q h{w.a[i][i]+conj(w.a[j][j]),w.a[i][j]-conj(w.a[j][i])};
   rows(y,i,j,v);if(abs(3*tr(y)-real(w.a[3-i-j][3-i-j])-tr(v*h))>1.e-12)abort();
 }cerr<<"200 SU3 subgroup trace checks passed\n";}
 vector<Task> jobs;Task t;while(cin>>t.N>>t.d>>t.L>>t.t>>t.ib>>t.rep>>t.therm>>t.meas>>t.seed)jobs.push_back(t);
 atomic<size_t> k(0);vector<thread> workers;
 for(int i=0;i<18;i++)workers.emplace_back([&]{for(;;){size_t j=k++;if(j>=jobs.size())break;Task a=jobs[j];if(a.N==2)run<Q>(a);else if(a.N==3)run<M>(a);else run<C>(a);}});
 for(auto &w:workers)w.join();
}
