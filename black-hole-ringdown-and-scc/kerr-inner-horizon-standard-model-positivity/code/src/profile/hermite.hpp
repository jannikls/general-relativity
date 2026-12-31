#pragma once
#include "kernel.hpp"
#include <vector>
using std::vector;
using Row=std::array<A,5>;
using Mat=vector<Row>;
using Vec=vector<A>;
inline A mid(A t){arb_get_mid_arb(t.a,t.a);return t;}
constexpr int w=7;
inline Mat matrix(A a,int n,bool lower){
 A c=-ratio(twice,w*w),d=a+ratio(w*w,2);
 Mat m(n);
 for(int k=0;k<n;k++)m[k][0]=w*(2*k+1)-sq(d)-ratio(twice*twice,w*w);
 for(int k=0;k<(lower?n-2:n+2);k++){
  Row row={sqrt(A(k*(k-1)))/(2*w),2*c*sqrt(ratio(k,2*w)),sq(c)+ratio(2*k+1,2*w)-d,
    2*c*sqrt(ratio(k+1,2*w)),sqrt(A((k+1)*(k+2)))/(2*w)};
  for(int i=0;i<5;i++)if(k+i>=2 && k+i<n+2)for(int j=0;j<=i;j++)if(k+j>=2)
    m[k+i-2][i-j]=m[k+i-2][i-j]+row[i]*row[j];
 }
 return m;
}
int inertia(Mat& m,A z,bool proposal=false){
 int cnt=0,n=m.size();
 for(int i=0;i<n;i++){
  A d=m[i][0]-z;
  if(proposal)d=mid(d);
  check(arb_is_finite(d.a)&&!arb_contains_zero(d.a),"pivot");
  cnt+=d<0;m[i][0]=d;
  for(int j=std::min(n-i-1,4);j>0;j--){
   A f=m[i+j][j]/d;
   if(proposal)f=mid(f);
   for(int k=1;k<=j;k++){
    A &v=m[i+j][j-k];arb_submul(v.a,f.a,m[i+k][k].a,prec);
    if(proposal)v=mid(v);
   }
   m[i+j][j]=f;
  }
 }
 return cnt;
}
double approximate(const Mat&mat,int mode){
 int n=mat.size(); using R=std::array<double,5>;
 vector<R> m(n),s;
 for(int i=0;i<n;i++)for(int j=0;j<5;j++)m[i][j]=mat[i][j].val();
 double lo=-30,hi=50;
 for(int l=0;l<40;l++){
  double z=(lo+hi)/2;s=m;int count=0;
  for(int i=0;i<n;i++){
   double d=s[i][0]-z;count+=d<0;if(d==0)d=1e-30;
   for(int j=std::min(n-i-1,4);j>0;j--){
    double f=s[i+j][j]/d;
    for(int k=1;k<=j;k++)s[i+j][j-k]-=f*s[i+k][k];
   }
  }
  if(count>mode)hi=z;else lo=z;
 }
 return lo;
}
struct Level {A e,u,du,err;};
Level eigen(A a,int mode,int n){
 Mat M=matrix(a,n+4,false);
 Mat L(M.begin(),M.begin()+n);
 A z=dy(approximate(L,mode)+1e-8);
 inertia(L,z,true);
 Vec v(n);v[0]=1;
 for(int j=0;j<6;j++){
  for(int i=0;i<n;i++)for(int k=1;k<=4&&k<=i;k++)v[i]=mid(v[i]-L[i][k]*v[i-k]);
  for(int i=n-1;i>=0;i--){
   v[i]=mid(v[i]/L[i][0]);
   for(int k=1;k<=4&&i+k<n;k++)v[i]=mid(v[i]-L[i+k][k]*v[i+k]);
  }
  A den=0;for(auto&r:v)den=den+sq(r);den=sqrt(den);for(auto&r:v)r=mid(r/den);
 }
 A norm=0,dot=0;Vec mv(n+4);
 for(int i=0;i<n+4;i++)for(int k=0;k<5 && k<=i;k++){
  if(i-k<n)mv[i]=mv[i]+M[i][k]*v[i-k];
  if(k&&i<n)mv[i-k]=mv[i-k]+M[i][k]*v[i];
 }
 for(int i=0;i<n;i++){norm=norm+sq(v[i]);dot=dot+v[i]*mv[i];}
 A E=mid(dot/norm),r=0;
 for(int i=0;i<n+4;i++)r=r+sq(mv[i]-(i<n?E*v[i]:A(0)));
 r=up(sqrt(up(r/norm)));
 check(r<ratio(1,1000),"residual");
 Mat low=matrix(a,70,true),high=matrix(a,70,false);
 check(inertia(low,E+2)==mode+1 && inertia(high,E-2)==mode,"spectral isolation");
 A x=ratio(twice,w*w),H0=sqrt(sqrt(w/pi()))*exp(-w*sq(x)/2),hm=0,f=0,df=0;
 for(int k=0;k<n;k++){
  f=f+v[k]*H0;df=df+v[k]*(sqrt(A(2*w*k))*hm-w*x*H0);
  A t=(sqrt(A(2*w))*x*H0-sqrt(A(k))*hm)/sqrt(A(k+1));hm=H0;H0=t;
 }
 return {err(E,r)+sq(a),err(f/sqrt(norm),10*r),err(df/sqrt(norm),100*r),r};
}
