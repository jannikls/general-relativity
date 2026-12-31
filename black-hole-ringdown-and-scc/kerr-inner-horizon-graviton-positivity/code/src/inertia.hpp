#include "growth.hpp"
// Two-sided index test independent of residual accuracy. A binary64 bisection
// chooses trial brackets for the compression. Neither endpoint is trusted.
B energy(int m,int l,B c){
 int i0=l-m,n=i0+28+int(c.guess());
 BS x(n+3),y(n+3),D(n),F(n),G(n),p(n),v(n);
 for(int i=0;i<n+3;i++){
  int j=m+i;
  x[i]=B(-2*m)/(j*(j+1));y[i]=sqrt(B(j*j-4)*(j*j-m*m)/(B(j*j)*(4*j*j-1)));
 }
 B cc=sqr(c),w=cc+4*c;
 vector<double>A(n),R(n),U(n);
 for(int i=0;i<n;i++){
  int j=m+i;D[i]=j*(j+1)+4*c*x[i]-cc*(sqr(x[i])+sqr(y[i])+sqr(y[i+1]));
  F[i]=y[i+1]*(4*c-cc*(x[i]+x[i+1]));G[i]=-cc*y[i+1]*y[i+2];
  A[i]=D[i].guess();R[i]=F[i].guess();U[i]=G[i].guess();
 }
 double left=-w.guess()-10,right=l*(l+1)+w.guess()+10;
 for(int k=0;k<52;k++){
  double e=(left+right)/2,p1=1,p2=1,z=0;int neg=0;
  for(int i=0;i<n;i++){
   double a=A[i]-e-z*z/p1-(i>1?U[i-2]*U[i-2]/p2:0);
   z=R[i]-(i?z*U[i-1]/p1:0);p2=p1;p1=a;neg+=a<0;
  }
  (neg>i0?right:left)=e;
 }
 auto count=[&](B t,B cut){
  int neg=0;
  for(int i=0;i<n;i++){
   B a=D[i]-t-(i>=n-2?cut:B()),b=F[i];
   if(i>1)a=a-sqr(G[i-2])/p[i-2];
   if(i){a=a-sqr(v[i-1])/p[i-1];b=b-v[i-1]*G[i-1]/p[i-1];}
   if(has0(a)||!arb_is_finite(a.x))return -1;
   p[i]=a;v[i]=b;neg+=a<0;
  }
  return neg;
 };
 for(double h:{1.e-6,1.e-4,.01,.1}){
  B lo=realball(left-h),hi=realball(right+h);
  B gap=(m+n)*(m+n+1)-w-lo;
  if(gap>0&&count(lo,sqr(w)/gap)==i0&&count(hi,0)==i0+1)return hull(lo,hi);
 }
 throw runtime_error("inertia");
}
