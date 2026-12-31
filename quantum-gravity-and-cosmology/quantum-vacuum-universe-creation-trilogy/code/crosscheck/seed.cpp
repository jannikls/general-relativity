// Independent convergence diagnostic. Characteristic method of lines, Heun on each family.
// No interval claim. The actual compact bump (including its primitive) is retained.
#include <flint/flint.h>
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;
constexpr double e2=1./4194304, delta=1./512;
constexpr int resolution=65536;
double table[resolution+1],norm;
double bump(double x){return x>0&&x<1?exp(-1/(x*(1-x))):0;}
double step(double x){
 if(x<=0)return 0;
 if(x>=1)return 1;
 int i=int(resolution*x);
 return table[i]+(x*resolution-i)*(table[i+1]-table[i]);
}
struct A {double r,d,m,q;
 A add(double h,A b)const{return {r+h*b.r,d+h*b.d,m+h*b.m,q+h*b.q};}
};
struct C {double k,t,v;
 C add(double h,C b)const{return {k+h*b.k,t+h*b.t,v+h*b.v};}
};
struct D {A z; C u;};
D rates(A a,C c){
 double r=a.r,w=a.m/r,l=c.k*(1-w),x=2*c.v/delta;
 double f=3*e2*step(x),p=a.d*c.k*r*3*e2*bump(x)/(delta*norm);
 return {{l,a.d*c.k*(w-f*r*r)/r,c.t*c.t/c.k+f*r*r*l,a.d*c.t/r-p},
 {-c.k*a.q*a.q/(a.d*r),-l*a.q/r-p,a.q/r}};
}
double data(double B,double y,double m,A& a,C& c){
 double x=40*(y-B),g=-40*delta*bump(x-1)/norm,t=1-step(x);
 double v=-2*y*t,p=sqrt(12-3*e2)*t,s=sqrt(1+v*v-m/y);
 double d=(1-v/s)/2;
 a={y,d,m,.5*y*(p/s-g)};
 c={.25/(d*s*s),.5*y*(p/s+g),delta*(1-step(x-1))};
 return y*y*(p*p+3*e2*step(2*c.v/delta)+g*g*s*s);
}
double solve(double B,double end,double span,int n){
 int nz=int(round(span*20480*n)),nu=1400*n;
 double dz=span/nz,m=4*B*B*B,y=B;
 vector<double> u(nu+nz+1);
 vector<A> a(u.size()),b(u.size()),j(u.size());
 C init{};
 // x=a_scale^2 solves x'=-2 sqrt(4-e^2+e^2 x^3); first-order expansion + Newton.
 for(int i=0;i<=nu;i++){
   double chi=B*exp(log(end)*i/nu),t=B-chi,x=1-4*t;
   for(int l=0;l<3;l++)x=1-4*t+e2/8*(1-x-(1-pow(x,4))/4);
   double s=sqrt(x),d=sqrt(4-e2+e2*x*x*x);
   u[nz+i]=B-2*chi;
   a[nz+i]={s*chi,.5*(s+chi*d/s),chi*chi*chi*d*d/(x*s),sqrt(12-3*e2)*chi/(2*s)};
 }
 data(B,B,m,a[nz],init);
 auto sweep=[&](int i, const vector<A>& row,C c,bool correct){
   const int start=i;
   D p=rates(row[i],c);
   while(true){
     if(correct){
       if(i>start) a[i]=a[i].add(.5*dz,j[i]).add(.5*dz,p.z);
     }else{
       j[i]=p.z;
       b[i]=a[i].add(dz,p.z);
     }
     if(i==nz+nu)break;
     double h=u[i+1]-u[i];
     auto v=rates(row[i+1],c.add(h,p.u));
     c=c.add(.5*h,p.u).add(.5*h,v.u);
     i++;
     p=rates(row[i],c);
   }
   return c;
 };
 C last{};
 for(int i=nz;i>0;i--){
   sweep(i,a,init,false);
   A tmp{}; C cc{};
   double k1=data(B,y,m,tmp,cc);
   double k2=data(B,y+.5*dz,m+.5*dz*k1,tmp,cc);
   double k3=data(B,y+.5*dz,m+.5*dz*k2,tmp,cc);
   double k4=data(B,y+dz,m+dz*k3,tmp,cc);
   m+=dz/6*(k1+2*k2+2*k3+k4);
   y=B+(nz-i+1)*dz;
   u[i-1]=-y;
   data(B,y,m,b[i-1],init);
   a[i-1]=b[i-1];
   last=sweep(i-1,b,init,true);
 }
 A v=a.back();
 assert(v.r>0&&v.d>0&&last.k>0);
 return v.m-v.r;
}
int main(){
 flint_set_num_threads(1);
 printf("FLINT %s\n",FLINT_VERSION);
 for(int i=1;i<=resolution;i++)table[i]=table[i-1]+bump((i-.5)/resolution)/resolution;
 norm=table[resolution];
 for(auto& x:table)x/=norm;
 double ex[][3]={{.2,1./2048,3520},{.201,1./2048,3520},{.202,2.5/2048,3200},{.204,9./2048,2880},{.206,8.5/2048,2464},{.209,8./2048,2240},{.213,18./2048,2048},{.215,.02,2096},{.217,.02,2096},{.219,.02,2096},{.221,.02,1856},{.225,42./2048,1696},{.229,42./2048,1568},{.233,44./2048,1472},{.237,52./2048,1408},{.241,46./2048,1280},{.2465,.0625,1568},{.25000000558793566,.0625,1568}};
 for(auto &r:ex){
   double c=solve(r[0],r[1],r[2]/81920,1),f=solve(r[0],r[1],r[2]/81920,2);
   printf("B=%.17g  coarse=%.10g fine=%.10g  change/abs=%.5g\n",r[0],c,f,fabs(c-f)/fabs(f));fflush(stdout);
   assert(c>1e-7&&f>1e-7&&fabs(c-f)<.05*f);
 }
 for(double B:{.251,.26,.30,.35,.40}){
   double x=B-.25;
   double d=sqrt(4-e2+e2*x*x*x);
   double slack=B-(1-x)/(2*sqrt(4-e2))-x/d;
   assert(slack>0);
   printf("core B=%g slack>=%.10g\n",B,slack);
 }
}
