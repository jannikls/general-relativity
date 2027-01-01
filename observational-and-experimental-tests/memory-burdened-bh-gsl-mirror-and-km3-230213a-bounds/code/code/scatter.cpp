// Independent numerical check: evolve (psi,d psi/d r*) in u=log(r-1), R=1.
// DOP853 main tableau only, mesh controlled by local timescale. Not interval validated.
#include <complex>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include "table.hpp"
using namespace std;
using C=complex<double>;
double potential(int s,int l,double z,double f){
 if(s==1) return (l+1)*z*z*((l+1)*f+sqrt(f)*(z*.5-f));
 return z*z*f*(l*(l+1)+(1-s*s*.25)*z);
}
double solve(int s,int l,double w,double step){
 const int N=24;
 double v[N+2]={}; double L=l*(l+1);
 if(s==1){
   double b=1;
   for(int j=0;j<=N-2;j++){
     v[j+2]-=(l+1)*b;v[j+3]+=1.5*(l+1)*b;b*=double(j-.5)/(j+1);
   }
   v[2]+=(l+1)*(l+1);v[3]-=(l+1)*(l+1);
 }else{v[2]=L;v[3]=1-s*s*.25-L;v[4]=s*s*.25-1;}
 // outgoing Jost function exp(i w r*) sum a_j/r^j
 C a[N+1]={1.},iw(0,w);
 for(int j=1;j<=N;j++){
   C t=(double(j*(j-1))+2.*iw*double(j-1))*a[j-1];
   if(j>1)t-=(j-2.)*(2*j-1.)*a[j-2];
   if(j>2)t+=(j-3.)*(j-1.)*a[j-3];
   for(int m=2;m<=j+1;m++)t-=v[m]*a[j+1-m];
   a[j]=t/(2.*iw*double(j));
 }
 double rmax=max(60.,22.*(l+1)/w),end=log(rmax-1),u=-80;
 C p=1,q=-iw,dp[12],dq[12];
 while(u<end){
   double z=1/(1+exp(u)), f=exp(u)*z;
   double du=min(end-u,step/(.65+w/z+(l+1)*sqrt(f)));
   for(int i=0;i<12;i++){
     double d=exp(u+du*cc[i]),r=1+d;
     C y=p,b=q;
     for(int j=0;j<i;j++){y+=aa[i][j]*dp[j];b+=aa[i][j]*dq[j];}
     dp[i]=du*r*b;dq[i]=du*r*(potential(s,l,1/r,d/r)-w*w)*y;
   }
   for(int j=0;j<12;j++){p+=bb[j]*dp[j];q+=bb[j]*dq[j];}
   u+=du;
 }
 double z=1/rmax; C y=0,d=0;
 for(int j=N;j>=0;j--){y=y*z+a[j];d=d*z+double(j)*a[j];}
 return 4*w*w/norm(p*(iw*y-z*(1-z)*d)-q*y);
}
int main(int argc,char**argv){
 double w,step=stod(argv[1]);int s,l;
 cout<<setprecision(17);
 while(cin>>s>>l>>w) cout<<solve(s,l,w,step)<<'\n';
}
