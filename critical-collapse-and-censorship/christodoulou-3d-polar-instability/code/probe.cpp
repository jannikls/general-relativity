// Floating point diagnostics only. y=logit z, everything divided by z^ell.
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cassert>
using C=std::complex<double>;
using namespace std;
template<int N> struct State{
 double h;
 array<C,N> a;
 State operator+(const State& t)const{State o{h+t.h}; for(int i=0;i<N;i++)o.a[i]=a[i]+t.a[i];return o;}
 State operator*(double t)const{State o{h*t}; for(int i=0;i<N;i++)o.a[i]=a[i]*t;return o;}
};
template<int N> struct System{
 double q,l; C s;
 State<N> rhs(double y,State<N> const& in,bool projection=false)const{
 double k=sqrt(q),b=1-q,L=l*(l+1),h=in.h,e=exp(-abs(y)),z=(y<0?e:1)/(1+e),d=(y<0?1:e)/(1+e);
 double G=1+q-d*(k+h)*(k+h),B=2-G,Z=z*B,H=z*k+(z-G)*h,M=G*(h*h-G+1);
 State<N> o{H/B};
 C A=z*(1.+s)-G;
 if constexpr(N==2){ // axial master/r
   auto [a,p]=in.a; o.a={d*p,A*p+(z*s+L*G-4*(G-1))*a};
 }else for(int i=0;i<N;i+=8){
   auto [c,t,f,p,w,j,v,m]=array<C,8>{in.a[i],in.a[i+1],in.a[i+2],in.a[i+3],in.a[i+4],in.a[i+5],in.a[i+6],in.a[i+7]};
   C P=G*(L*(L-2)/4*c+(L/2+1)*m)-L/2*(j+4.*w),V=P-G*v;
   // p = Df + v Dh/(b-s)
   C R=d*p-v*H/(b-s);
   o.a[i]=d*t;
   o.a[i+1]=N==8?C{}:A*t+z*s*c+2.*j+4.*w-2*G*m;
   o.a[i+2]=R;
   o.a[i+3]=A*p+(z*s+G*L)*f-L*h*w-P*h+
       (v*((-b+z*(k+h)*(k+h)+s)*H+Z*(k+h)-M*h)+V*H)/(b-s);
   if(projection && q>0){
     // N(h) at the cone along the limiting transport. Remove its three transients.
     C P0=P+(1+q)*v*h*h/(b-s),f0=f+v*h/(b-s);
     auto force=[&](double t){
       double a=1/k+t,g=1+q;
       C W=P0-g*v*a*a/(b-s);
       return (s+g*L)*(f0-v*a/(b-s))-L*a*w-W*a+
         (v*((-b+(k+a)*(k+a)+s)*(-q*t)+b*(k+a)-g*(a*a-q)*a)-(W-g*v)*q*t)/(b-s);
     };
     double T=h-1/k;
     C e0=force(0),ep=force(T)-e0,em=force(-T)-e0;
     C n2=(ep+em)/2.,n3=(force(2*T)-e0-2.*ep-2.*n2)/6.,n1=ep-n2-n3;
     o.a[i+3]=(s*(o.a[i+3]-2*q*n2/(s+q)-3*q*n3/(s+2*q))-q*n1)/(s+q);
   }
   o.a[i+4]=d*(B*w+j);
   o.a[i+5]=-d*(G+1-h*h)*j+G*(d*((L-2)/2*t-2.*m+4*h*f)+2*h*R);
   o.a[i+6]=d*V; o.a[i+7]=2*h*R;
 }
 if(!projection) for(int i=0;i<N;i++)o.a[i]=o.a[i]/B-l*d*in.a[i];
 return o;
 }
 double constraint(double y,State<N> const& a)const{
   if constexpr(N==2)return 0;
   double z=1/(1+exp(-y)),d=1-z,k=sqrt(q),h=a.h,G=1+q-d*(h+k)*(h+k),L=l*(l+1);
   auto v=rhs(y,a,true).a;
   double err=0;
   for(int i=0;i<N;i+=8){
     auto [c,t,f,p,w,j,r,m]=array<C,8>{a.a[i],a.a[i+1],a.a[i+2],a.a[i+3],a.a[i+4],a.a[i+5],a.a[i+6],a.a[i+7]};
     C dm=v[i+7]/d,dj=v[i+5]/d,dr=v[i+6]/d;
     C e=(L-2)/2*t+dm-2.*m+4*h*f+2.*w+dr+(G-1+h*h)*r
       -z/2*((L-2)/2*(s*c+t)+(s*j+dj-(h*h-G+1)*j)/G+4*(k+h)*f+s*m+dm);
     err=max(err,abs(e)/(1+abs(t)+abs(dm)+abs(r)+abs(w)+abs(f)+abs(j)));
   }
   return err;
 }
 C shoot(int res,int stop,int start=16,double *error=nullptr)const{
   State<N> a{sqrt(q)*exp(-start)/2};
   if constexpr(N==2)a.a={1.,l};
   else{
     a.a[2]=1; a.a[3]=l;
     if constexpr(N==16){a.a[8]=1;a.a[9]=l;a.a[12]=l/2;a.a[13]=l*(l-1)/2;a.a[14]=-l*(l+1)/2;}
   }
   double dt=1./res;
   for(int i=-start*res;i<stop*res;i++){
     double x=i*dt;
     if(error && i%res==0 && x>=-6 && x<=6)*error=max(*error,constraint(x,a));
     auto k1=rhs(x,a),k2=rhs(x+dt/2,a+k1*(dt/2)),k3=rhs(x+dt/2,a+k2*(dt/2)),k4=rhs(x+dt,a+k3*dt);
     a=a+(k1+(k2+k3)*2+k4)*(dt/6);
   }
   auto v=rhs(stop,a,true).a;
   C fac=exp((q-s)*double(stop)/(1-q));
   if constexpr(N==2)return v[1]*fac;
   if constexpr(N==8)return v[3]*fac;
   if constexpr(N==16)return (v[3]*v[9]-v[1]*v[11])*fac*fac;
 }
};
template<int N>void scan(double q,int l){
 for(int i=0;i<=6;i++)for(int j=0;j<=32;j++){
   C s(i/12.,j/8.);
   System<N> m{q,double(l),s};
   C a=m.shoot(24,12),b=m.shoot(32,18),c=m.shoot(48,18,20);
   assert(isfinite(abs(a)+abs(b)+abs(c)));
   cout<<(N==2?"A":"P")<<","<<q<<","<<l<<","<<s.real()<<","<<s.imag()<<","<<c.real()<<","<<c.imag()<<","<<abs(b-c)/max(abs(c),1e-30)<<","<<abs(a-c)/max(abs(c),1e-30)<<"\n";
 }
}
template<int N>void hunt(double q,int l,int res,int stop,int start){
 double lo=0,hi=0.49;
 auto F=[&](double s,double *err=nullptr){return System<N>{q,double(l),s}.shoot(res,stop,start,err).real();};
 if(!(F(lo)<0&&F(hi)>0)){cerr<<"no bracket "<<q<<" "<<l<<" "<<F(lo)<<" "<<F(hi)<<endl;return;}
 for(int j=0;j<42;j++){double x=(lo+hi)/2;if(F(x)<0)lo=x;else hi=x;}
 double err=0; F(lo,&err);
 cout<<q<<","<<l<<","<<res<<","<<stop<<","<<start<<","<<lo<<","<<err<<"\n";
}
int main(int argc,char**){
 if(argc>1){
 cout<<setprecision(15)<<"q,ell,res,stop,start,root,constraint_rel\n";
 for(int l:{2,3,4,6,8,12,16,24,32,48,64}) for(int i:{1,2})hunt<16>(1./16,l,96*i,38+4*i,28+4*i);
 return 0;
 }
 cout<<setprecision(15);
 for(int n:{4,8,16,32,64,100,256,1024,4096,16384}) for(int l=2;l<=4;l++)hunt<16>(1./n,l,112,35,30);
}
