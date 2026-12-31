// Independent finite quadrature. Negative helicity radial evolution in omega*(r-r+).
// Angular moments by matrix polynomials; no angular collocation.
#include <complex>
#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <thread>
#include <atomic>
#include <array>
#include <stdexcept>
using namespace std;
using C=complex<double>; const C I(0,1);
const double pi=acos(-1.);
constexpr int J=48, K=17;
using Vec=array<double,J>;using Moments=array<double,K>;
struct Angular{
 Vec a{},b{},v{},d{},e{},f{};
 int n; double E;
 Angular(double h,double l,double m,double c){
  double low=max(h,abs(m));int k=l-low;n=k+19+int(c);
  if(n+2>=J) throw runtime_error("angular size");
  for(int i=0;i<n+2;i++){
   double j=low+i,r=j+1;
   a[i]=j?-m*h/j/r:0;b[i]=sqrt((r*r-m*m)*(r*r-h*h)/(4*r*r-1))/r;
  }
  for(int i=0;i<n;i++){
   double j=low+i;
   d[i]=j*(j+1)-h*(h+1)+2*h*c*a[i]-c*c*(a[i]*a[i]+b[i]*b[i]+(i?b[i-1]*b[i-1]:0));
   e[i]=b[i]*c*(2*h-c*(a[i]+a[i+1])); f[i]=-c*c*b[i]*b[i+1];
  }
  // Rationally shifted LDL solve, with inertia to isolate the requested eigenpair.
  auto solve=[&](double z,bool inv){
   Vec D=d,B=e;
   int count=0;
   for(int i=0;i<n;i++){
    D[i]-=z;if(abs(D[i])<1e-80)D[i]=1e-80;count+=D[i]<0;
    if(i+1<n){
     double g=B[i]/D[i]; D[i+1]-=g*B[i];B[i+1]-=g*f[i];
     if(inv)v[i+1]-=g*v[i];
     if(i+2<n){D[i+2]-=f[i]*f[i]/D[i];if(inv)v[i+2]-=f[i]/D[i]*v[i];}
    }
   }
   if(inv){
    double norm=0;
    for(int i=n-1;i>=0;i--){
      v[i]=(v[i]-B[i]*v[i+1]-f[i]*v[i+2])/D[i];norm+=v[i]*v[i];
    }
    norm=sqrt(norm);for(int i=0;i<n;i++)v[i]/=norm;
   }
   return count;
  };
  double top=l*(l+1)-h*(h+1)+2*h*c+1,bot=top-4*h*c-c*c-2;
  for(int i=0;i<32;i++){double z=(bot+top)*.5;if(solve(z,false)>k)top=z;else bot=z;}
  v[k]=1;
  for(int i=0;i<3;i++)solve(top+1.e-7,true);
  E=0;for(int i=0;i<n;i++)E+=v[i]*(d[i]*v[i]+2*e[i]*v[i+1]+2*f[i]*v[i+2]);
 }
 Moments moments() const {
  Moments out{};out[0]=1; Vec u=v,old{};
  for(int j=1;j<=2*(K-1);j++){
   double y=0;
   for(int i=0;i<n;i++){
    double x=a[i]*u[i]+b[i]*u[i+1]+(i?b[i-1]*u[i-1]:0);
    old[i]=((2*j-1)*x-(j-1)*old[i])/j;y+=v[i]*old[i];
   }
   swap(u,old);if(!(j%2))out[j/2]=y;
  }
  return out;
 }
};
double transmission(double a,double h,double l,double m,double w,double E){
 double p=1+sqrt(1-a*a),d=2*w*(p-1),c=a*w,lambda=E+c*(c-2*m);
 double k=2*p*w-a*m,t=w*p;
 // Horizon IVP for -h. lambda_- = lambda_+ + 2h.
 C y=1,dy=0;
 constexpr int N=52;
 double u=0, stop=max(34.,l*l+18.)-t;
 while(u<stop){
  double r=t+u,D=u*(u+d),B=d+2*u,H=w*k+u*(2*t+u);
  C P=(1+h)*B-2.*I*H, Q=-lambda-(4*h+2)*I*r, P1=2*(1+h)-4.*I*r,Q1=-(4*h+2)*I;
  double z=u?min({.36*u,1.9,3.8*D/abs(P),stop-u}):min(.32*d,.45);
  C A=0,F=y,G=dy*z,sum=y,ds=0;
  for(int i=0;i<N;i++){
   C R=z*(i*(i-1.)+double(i)*P1+Q)*F+z*z*(Q1-2.*I*(i-1.))*A;
   if(!u)G=-R/((i+1.)*(P+i*d));
   sum+=G;ds+=(i+1.)*G;
   C next=u?-z*((i+1.)*(P+i*B)*G+R)/(D*(i+1.)*(i+2.)):C(0);
   A=F;F=G;G=next;
  }
  u+=z;y=sum;dy=ds/z;
 }
 // Jost column: conjugate +h incoming solution; expand in 1/(omega*r).
 double U=u+t,b=2*h-1;C s=1,sp=0,T=1,A=0,B=0;
 for(int j=0;j<40;j++){
  double r=b-j;
  C q=(r*(r+1-2*h)-lambda-2*h)*T
    -2.*(r+1)*(w*(r+1-h)+I*c*(c-m))*A/U
    +c*c*(r+2)*(r+1)*B/(U*U);
  B=A;A=T;T=I*q/(2*(j+1)*U);s+=T;sp-=(j+1.)*T/U;
 }
 double D=u*(u+d),H=w*k+u*(2*t+u);
 C inc=pow(U/w,b)*(y*(D*conj(sp+b*s/U)+(2.*I*H-h*(2*u+d))*conj(s))-dy*D*conj(s))/(2.*I*w*w);
 double z=k/w,bb=(p-1)/w;
 double F=h==0?z:h==.5?z*z+bb*bb/4:h==1?z*(z*z+bb*bb):z*(z*z+bb*bb)*(z*z+4*bb*bb);
 return F/norm(inc);
}
#ifndef SINGLE
double entropy(double n,bool fermion){
 if(n<=0||(fermion&&n>=1))return 0;
 return -n*log(n)+(fermion?-(1-n)*log1p(-n):(1+n)*log1p(n));
}
struct Job{double a;int h2,L,n;string run;};
string integrate(Job j){
 double a=j.a,h=j.h2*.5,s=sqrt(1-a*a),om=a/(2*(1+s)),temp=s/(4*pi*(1+s));
 bool f=j.h2==1;
 ostringstream o;o<<setprecision(17);
 vector<pair<double,double>> gl;
 for(int k=0;k<j.n;k++){
  double q=cos(pi*(k+.75)/(j.n+.5)),der=0;
  for(int it=0;it<10;it++){
   double y=1,b=0;
   for(int r=1;r<=j.n;r++){double g=((2*r-1)*q*y-(r-1)*b)/r;b=y;y=g;}
   der=j.n*(b-q*y)/(1-q*q);q-=y/der;
  }
  gl.emplace_back((q+1)/2,1/((1-q*q)*der*der));
 }
 for(double l=h;l<=j.L+.5;l++){
  long double R[2][K]={},F[6]={};
  for(double m=-l;m<=l;m++){
   double w0=om*m;
   auto band=[&](int side,double lo,double hi){
    for(auto [v,wt]:gl){
     double x=lo+(hi-lo)*v,w=w0+side*x*temp;
     if(!(w>0))throw runtime_error("w");
     Angular mat(h,l,m,a*w);
     double g=transmission(a,h,l,m,w,mat.E);
     if(!isfinite(g)||g>1.00001||g*(f?1:side)<0)throw runtime_error("bad mode");
     double n=f?1/(exp(x)+1):1/expm1(x);
     double em=g*(side>0?n:f?1-n:-1-n);
     double np=n-side*em;
     double A=entropy(n,f)-entropy(np,f),T=-side*x*em;
     double r=wt*(hi-lo)*temp*(h?2:1)/(2*pi);
     F[0]+=r*w*em; F[1]+=r*m*em;F[2]+=r*entropy(em,f);
     F[3+(side<0)]+=r*A;F[5]+=r*(A+T);
     if(A!=0||T!=0){
      auto mu=mat.moments();
      for(int k=0;k<K;k++){R[0][k]+=r*A*mu[k]; R[1][k]+=r*T*mu[k];}
     }
    }
   };
   // Integral in thermal units, linear panels around the line, split both wings.
   for(int side:{1,-1}){
    double lo=side>0?max(0.,-w0/temp):0,hi=side>0?46:w0/temp;
    while(lo<hi){double to=min(hi,lo+(lo<4?1.:lo<16?3.:lo<44?6.:10.));band(side,lo,to);lo=to;}
   }
  }
  o<<j.run<<" "<<a<<" "<<j.h2<<" "<<l<<" "<<j.L<<" "<<j.n;
  for(auto x:F)o<<" "<<x;
  for(auto &row:R) for(auto x:row)o<<" "<<x;
  o<<"\n";
 }
 return o.str();
}
int main(int argc,char**argv){
 vector<Job> jobs;Job j;
 while(cin>>j.a>>j.h2>>j.L>>j.n>>j.run)jobs.push_back(j);
 vector<string> ans(jobs.size());atomic<size_t> next{0};
 vector<thread> threads;
 for(int w=0;w<atoi(argv[1]);w++)threads.emplace_back([&]{
  for(size_t k;(k=next++)<jobs.size();) ans[k]=integrate(jobs[k]);
 });
 for(auto &t:threads)t.join();
 for(auto &a:ans)cout<<a;
}
#else
int main(){double a,h,l,m,w;while(cin>>a>>h>>l>>m>>w){Angular q(h,l,m,a*w);cout<<setprecision(17)<<q.E<<" "<<transmission(a,h,l,m,w,q.E)<<"\n";}}
#endif
