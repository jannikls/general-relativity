// Characteristic free evolution. Constraint residuals are diagnostics only.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace {
double sq(double x){return x*x;}
using Vec=std::vector<double>;
struct State {
 Vec nu,g,h;
 explicit State(int n):nu(n+1),g(n+1),h(n+1){}
 void combine(const State& a,const State& b,double t){
   for(size_t i=0;i<nu.size();i++){
     nu[i]=a.nu[i]+t*b.nu[i];g[i]=a.g[i]+t*b.g[i];h[i]=a.h[i]+t*b.h[i];
   }
 }
};
struct Case{double Q,mu,A,B;int duration;double L;bool late;};
struct Evolution{
 const int n,nt;
 const bool late;
 const double L;
 static double horizon(double q,double l,int outer){
    double x=1+outer*std::sqrt(1-q);
    for(int k=0;k<12;k++)x-=(x*x-2*x+q-l*x*x*x*x/3)/(2*x-2-4*l*x*x*x/3);
    return x;
 }
 double kg(double x){return std::abs((x-1-2*L*x*x*x/3)/sq(x));}
 double rmin=10,peak=0;
 const double du,dv,q2,s,rp,rm,kp,km,mu,amp,seed,stretch,span;
 Vec rh,lh,r,S,f,la,p,sv,tmp,past,old,energy,trace;
 State y,work,k1,k2,k3,k4;
 double cu=0,cv=0,band=0,control=0,aff=0,change=0;
 static constexpr double v0=12,umax=0.36;
 Evolution(Case c,int N,int freq):
    n(N),nt(freq*c.duration),late(c.late),L(c.L),du(1./n),dv(1./freq),q2(sq(c.Q)),s(sq(c.mu)),
    rp(horizon(q2,L,1)),rm(horizon(q2,L,-1)),kp(late?-0.12:kg(rp)),km(kg(rm)),
    mu(c.mu),amp(c.A),seed(c.B),stretch(late?1:0.1*std::exp(-kp*c.duration)),span(std::log1p((late?0.035:umax)/stretch)),
    rh(2*nt+1),lh(2*nt+1),r(n+1),S(n+1),f(n+1),la(n+1),p(n+1),sv(n+1),tmp(n+1),
    past(n+1),old(n+1),energy(n+1),trace(nt+1),y(n),work(n),k1(n),k2(n),k3(n),k4(n) {
    // At u=0 solve the Raychaudhuri ODE backwards, including a 128-unit buffer.
    double radius=rp,speed=0,dt=-dv/2;
    auto acc=[&](double v,double R,double l){return kp*l-R*sq(taildot(v));};
    if(late){radius=rm;speed=-0.00001;dt=dv/2;}
    for(int j=late?0:2*nt+256*freq;late?j<=2*nt:j>=0;j+=late?1:-1){
      if(j<=2*nt){rh[j]=radius;lh[j]=speed;}
      double v=v0+j*dv/2;
      double a=acc(v,radius,speed),b1=speed+dt*a/2;
      double b=acc(v+dt/2,radius+dt*speed/2,b1),c1=speed+dt*b/2;
      double d=acc(v+dt/2,radius+dt*b1/2,c1),d1=speed+dt*d;
      double e=acc(v+dt,radius+dt*c1,d1);
      radius+=dt*(speed+2*b1+2*c1+d1)/6;
      speed+=dt*(a+2*b+2*d+e)/6;
    }
    for(int i=0;i<=n;i++){
      double U=stretch*std::expm1(span*(i*du)),J=span*(U+stretch);
      y.nu[i]=-J;y.g[i]=seed*J/umax;
      y.h[i]=span-(rh[0]-U)*J*sq(seed/umax);
    }
 }
 double tail(double v)const{return amp*std::pow(v,-5./6)*std::cos(mu*v);}
 double taildot(double v)const{return -amp*std::pow(v,-5./6)*(mu*std::sin(mu*v)+5*std::cos(mu*v)/(6*v));}
 // Fourth-order prefix quadrature. Each cell integrates a cubic interpolant.
 void prefix(Vec& out,double start,const Vec& z){
   double d=du/24;
   out[0]=start;out[1]=start+d*(9*z[0]+19*z[1]-5*z[2]+z[3]);
   for(int i=2;i<n;i++)out[i]=out[i-1]+d*(13*(z[i-1]+z[i])-z[i-2]-z[i+1]);
   out[n]=out[n-1]+d*(9*z[n]+19*z[n-1]-5*z[n-2]+z[n-3]);
 }
 void rhs(const State& a,int j,State& out){
   double v=v0+dv*j/2;
   prefix(r,rh[j],a.nu);prefix(f,tail(v),a.g);
   prefix(S,std::log((late?0.002:2)*span*stretch)+kp*(v-v0),a.h);
   for(int i=0;i<=n;i++){
     if(!(r[i]>0.05&&r[i]<2&&std::abs(S[i])<200))throw std::runtime_error("domain");
     tmp[i]=-0.25*std::exp(S[i])*(1-q2/sq(r[i])-(s*sq(f[i])+L)*sq(r[i]));
   }
   prefix(la,rh[j]*lh[j],tmp);
   for(int i=0;i<=n;i++){
     la[i]/=r[i];out.nu[i]=(tmp[i]-a.nu[i]*la[i])/r[i];
     tmp[i]=-la[i]*a.g[i]-0.25*s*r[i]*f[i]*std::exp(S[i]);
   }
   prefix(p,rh[j]*taildot(v),tmp);
   for(int i=0;i<=n;i++){
     p[i]/=r[i];out.g[i]=(tmp[i]-a.nu[i]*p[i])/r[i];
     out.h[i]=(2*a.nu[i]*la[i]+0.5*std::exp(S[i])*(1-2*q2/sq(r[i])))/sq(r[i])-2*a.g[i]*p[i];
   }
   prefix(sv,kp,out.h);
 }
 double mass(int i)const{return 0.5*r[i]*(1+q2/sq(r[i])-L*sq(r[i])/3+4*y.nu[i]*la[i]*std::exp(-S[i]));}
 void monitor(int j,bool output,int id){
   double v=v0+j*dv,weight=(j==0||j==nt?0.5:1)*dv;
   double vres=0;
   for(int i=0;i<=n;i++){
     if(i>=2&&i<=n-2){
       double duu=(y.nu[i+1]-y.nu[i-1])/(2*du),b=y.h[i]*y.nu[i],d=r[i]*sq(y.g[i]);
       cu=std::max(cu,std::abs(duu-b+d)/(1+std::abs(duu)+std::abs(b)+d));
     }
     if(j>=2)cv=std::max(cv,std::abs((la[i]-old[i])/(2*dv)+past[i]));
     old[i]=energy[i];energy[i]=la[i];past[i]=-sv[i]*la[i]+r[i]*sq(p[i]);
     if(i>=3*n/4)vres+=(i==3*n/4||i==n?0.5:1)*du*sq(p[i]);
     if(!std::isfinite(p[i]+sv[i]+la[i]))throw std::runtime_error("nonfinite evolution");
   }
   // V'(v)=F(1,v) for the band. Also track the outer ray affinely.
   band+=weight*vres*std::exp(-S[n]);aff+=weight*sq(p[n])*std::exp(-S[n]);
   rmin=std::min(rmin,r[n]);peak=std::max(peak,std::abs(sv[n]));double m=mass(n);trace[j]=m;
   if(!(m>0&&std::isfinite(m+band+aff)))throw std::runtime_error("mass or energy");
   if(amp==0&&seed==0)control=std::max(control,std::abs(m-1));
   if(j>0)change=std::min(change,m-trace[j-1]);
   if(output&&j%(nt/(late?936:200))==0)std::cout<<"ray,"<<id<<","<<v<<","<<r[n]<<","<<S[n]<<","<<p[n]<<","<<m<<","<<sv[n]<<","<<la[n]<<","<<y.nu[n]<<"\n";
 }
 void run(int id,bool output){
   for(int j=0;j<=nt;j++){
     rhs(y,2*j,k1);monitor(j,output,id);
     if(j==nt)break;
     work.combine(y,k1,dv/2);rhs(work,2*j+1,k2);
     work.combine(y,k2,dv/2);rhs(work,2*j+1,k3);
     work.combine(y,k3,dv);rhs(work,2*j+2,k4);
     for(auto [b,t]:std::array<std::pair<State*,double>,4>{{{&k1,dv/6},{&k2,dv/3},{&k3,dv/3},{&k4,dv/6}}})
       y.combine(y,*b,t);
   }
   double xy=0,xx=0;
   for(int j=nt/2;j<=nt;j++){
     double x=(j-0.75*nt)*dv;
     xy+=x*std::log(trace[j]);xx+=sq(x);
   }
   std::cout<<"end,"<<id<<","<<n<<","<<nt<<","<<km<<","<<r[n]<<","<<S[n]<<","<<trace[nt]<<","<<band
            <<","<<aff<<","<<cu<<","<<cv<<","<<xy/xx<<","<<control<<","<<change<<","<<rh[0]<<","<<rmin<<","<<peak<<","<<mu<<","<<L<<","<<kp<<"\n";
 }
};
}
int main(int argc,char** argv){
 try{
   if(argc!=4)throw std::runtime_error("case level trace");
   int i=std::stoi(argv[1]),level=std::stoi(argv[2]);
   if(i<0||i>=26||level<0||level>2)throw std::runtime_error("level");
   bool late=i>=14,control=i>=12&&!late;
   int k=late?i-14:i;
   double mu=std::array<double,6>{0,.03,.04866,.10,.25,.50}[k%6];
   Case c{.94,mu,control?0:.06,control?0:.035,late?468:50,
          (control?i%2:k/6)?.018:0.,late};
   std::cout<<std::scientific<<std::setprecision(12);
   Evolution(c,(late?32:512)<<level,(late?4:32)<<level).run(i,std::stoi(argv[3])==1);
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
