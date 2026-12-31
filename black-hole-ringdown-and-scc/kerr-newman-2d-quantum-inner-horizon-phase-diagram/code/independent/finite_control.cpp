// Independent finite samples, long double, no input files.
// Generic polynomial operator in the Boyer-Lindquist radius, tilted contour,
// extrapolation in 1/r. Scalar and axial interior via regular-regular Wronskian.
#include <iostream>
#include <iomanip>
#include <complex>
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <string>
#include <thread>
#include <atomic>
#include <sstream>
using namespace std;
using F=long double; using Z=complex<F>; using Poly=array<Z,5>;
const Z I(0,1); const F pi=acosl(-1);
struct State{ Z y,dy; };
struct Operator{
 Poly a,b,c;
 static Poly shift(Poly p,Z r,Z h){
   // Taylor shift by synthetic translation, then switch to unit step
   for(int i=1;i<=4;i++)for(int j=4;j>=i;j--)p[j-1]+=r*p[j];
   Z t=1;for(auto &u:p){u*=t;t*=h;}
   return p;
 }
 State go(Z r,Z h,int singular,int order,State at={1,0}) const{
   Poly A=shift(a,r,h),B=shift(b,r,h),C=shift(c,r,h);
   for(auto &u:B)u*=h;
   for(auto &u:C)u*=h*h;
   int start=singular?1:0;
   Z alpha=singular==2?1.L-B[0]/A[1]:Z(0);
   // coefficient of u^(j+alpha-2+start) for u=(R-r)/h
   Z f[150]={at.y,h*at.dy};
   for(int j=2-start;j<=order;j++){
     Z res=0;
     for(int k=1;k<=min(j,6-start);k++){
       Z z=alpha+F(j-k);
       int i=k+start;
       res+=f[j-k]*(((i<=4?A[i]*(z-1.L):Z(0))+(i<=5?B[i-1]:Z(0)))*z+(i>=2?C[i-2]:Z(0)));
     }
     Z z=alpha+F(j);
     f[j]=-res/(z*(A[start]*(z-1.L)+(start?B[0]:Z(0))));
   }
   Z value=0,diff=0;
   for(int j=order;j>=0;--j){value+=f[j];diff+=F(j)*f[j];}
   return {value,(diff+alpha*value)/h};
 }
 F incident(F d,F w,int power) const{
   Z path(0.19L,1),origin(1+d);
   F b=min(.35L*d,.9L/w);
   State sol=go(origin,b*path,1,55);
   // Interpolate the slow branch at inverse radius zero. No asymptotic coefficients.
   vector<Z> inv,y;
   for(int i=0;i<9;i++){
     F target=26*powl(1.29L,i)/w;
     while(b<target){
       F h=min({.32L*b,3.L/w,target-b});
       sol=go(origin+b*path,path*h,0,56,sol); b+=h;
     }
     Z rr=origin+path*b;
     inv.push_back(1.L/rr);y.push_back(sol.y/pow(rr,power));
   }
   for(int k=1;k<9;k++)for(int j=0;j<9-k;j++)
     y[j]=(inv[j]*y[j+1]-inv[j+k]*y[j])/(inv[j]-inv[j+k]);
   return norm(y[0]);
 }
};
struct Geometry{
 F Q,a,d,ap,am,k;
 Geometry(F q,F A): Q(q),a(A),d(sqrtl(1-Q*Q-a*a)),ap(2+2*d-Q*Q),am(2-2*d-Q*Q),k(d/am){}
 F energy(int spin,int l,int m,F w,F L) const{
   F h=a*a+Q*Q,q=w-m*a/ap,p=w-m*a/am;
   F n=1/expm1l(2*pi*p/k);
   Operator op;
   if(spin<0){
     F b=3+(spin==-1?-1:1)*sqrtl(9+4*h*(L-2));
     // Unscaled axial variable, multiply the equation by r^4
     op={{0,0,h,-2,1},{0,-2*h,2,0,-2.L*I*w},{-4*h,b,-L}};
   }else{
     op={{h,-2,1},{2.L*(spin-1)-2.L*I*(w*a*a-m*a),2.L*(1-spin),-2.L*I*w},
           {F(spin*(spin-1))-L,2.L*I*w*F(2*spin-1)}};
   }
   State o=op.go(1+d,-d,1,126),i=op.go(1-d,d,1,126);
   Z wr=o.y*i.dy-i.y*o.dy;
   F j=op.incident(d,w,spin<0?0:2*spin-1);
   if(spin<0)return w*(norm(d*d*wr)/(4*w*w)-n)/j;
   if(!spin)return (norm(d*d*wr)/(4*am)-p*q*ap*n)/(w*j);
   State u=op.go(1-d,d,2,126);
   F tr=norm((o.y*u.dy-u.y*o.dy)/(i.y*u.dy-u.y*i.dy));
   auto wt=[&](F A){return 1/(A*(spin==1?1:4*(d*d+A*A*w*w)));};
   return (wt(am)*tr-wt(ap)*(1+n))*(spin==1?w:4*w*w*w)/j;
 }
};
// The angular matrix is tridiagonal in each parity. Evaluate two continued
// fractions bordering the chosen diagonal, then propagate amplitude ratios.
pair<F,F> angular(int l,int m,F x,bool pole){
 m=abs(m);int first=pole?(l%2):m,j=(l-first)/2;
 F diag[20],off[20],ratio[20]={},val[20],b[20];
 auto link=[&](int k){return k>m?sqrtl(F(k*k-m*m)/(4*k*k-1)):0.L;};
 for(int i=0;i<20;i++){
   int u=first+2*i;
   diag[i]=u*(u+1)-x*x*(pow(link(u),2)+pow(link(u+1),2));
   off[i]=-x*x*link(u+1)*link(u+2);
   if(pole)b[i]=sqrtl(u+.5L);
   else if(i)b[i]=-b[i-1]*link(u-1)/link(u);
   else{ b[i]=1/sqrtl(2);for(int k=1;k<=m;k++)b[i]*=sqrtl(1+.5L/k);}
 }
 F e=diag[j];
 for(int it=0;it<25;it++){
   for(int i=0;i<j;i++)ratio[i]=off[i]/(e-diag[i]-(i?off[i-1]*ratio[i-1]:0));
   for(int i=19;i>j;i--)ratio[i]=off[i-1]/(e-diag[i]-(i<19?off[i]*ratio[i+1]:0));
   e=diag[j]+(j?off[j-1]*ratio[j-1]:0)+off[j]*ratio[j+1];
 }
 val[j]=1;
 for(int i=j-1;i>=0;i--)val[i]=val[i+1]*ratio[i];
 for(int i=j+1;i<20;i++)val[i]=val[i-1]*ratio[i];
 F y=0,d=0;
 for(int i=0;i<20;i++){y+=b[i]*val[i];d+=val[i]*val[i];}
 return {e+x*x,y*y/d};
}
struct Job{string sys; F Q,a; int cap,mm,nodes;};
string run(Job t){
 auto [sys,Q,a,cap,mm,N]=t;
 Geometry g(Q,a); bool pole=sys=="pole",sc=pole||sys=="eq";
 F total=0;
 for(int m=-mm;m<=mm;m++){
   F top=max(0.L,m*a/g.am)+g.k*(sc?5.4L:4.7L);
   vector<F> cuts{0,top};
   for(F z:{m*a/g.ap,m*a/g.am})if(z>0&&z<top)cuts.push_back(z);
   for(F z=.087L;z<top;z+=.088L+.098L*z)cuts.push_back(z);
   sort(cuts.begin(),cuts.end());
   for(int idx=1;idx<int(cuts.size());idx++){
     F half=(cuts[idx]-cuts[idx-1])/2;
     if(half<1.e-14L)continue;
     // Open Fejer type I quadrature, no Gauss nodes.
     for(int j=0;j<N;j++){
       F z=pi*(j+.5L)/N,w=cuts[idx-1]+half*(1+cosl(z)),wt=1;
       for(int i=1;i<=N/2;i++)wt-=2*cosl(2*i*z)/(4*i*i-1);
       F mode=0;
       for(int l=sc?abs(m):1;l<=cap;l+=(sys=="eq"?2:1)){
         if(sc){
           auto [E,y]=angular(l,m,w*a,pole);
           mode+=y*g.energy(0,l,m,w,E-2*m*w*a);
         }else for(int s=1;s<=min(2,l);s++)mode+=(2*l+1)*g.energy(sys=="df"?s:-s,l,0,w,l*(l+1));
       }
       total+=mode*half*2*wt/N;
     }
   }
 }
 total*=g.am/(4*pi*pi*g.d*g.d);
 if(!isfinite(total))throw runtime_error("unresolved");
 ostringstream o;o<<sys<<" "<<Q<<" "<<a<<" L "<<cap<<" m "<<mm<<" N "<<N<<" C "<<setprecision(13)<<total;
 return o.str();
}
int main(){
 vector<Job> jobs;Job j;
 while(cin>>j.sys>>j.Q>>j.a>>j.cap>>j.mm>>j.nodes)jobs.push_back(j);
 vector<string> ans(jobs.size());atomic<size_t> count(0);
 auto f=[&](){for(;;){size_t n=count++;if(n>=jobs.size())break;ans[n]=run(jobs[n]);}};
 thread a(f),b(f);f();a.join();b.join();
 for(auto& row:ans)cout<<row<<"\n";
}
