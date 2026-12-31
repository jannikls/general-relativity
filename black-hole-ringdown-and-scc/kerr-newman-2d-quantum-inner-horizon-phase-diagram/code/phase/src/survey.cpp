#include "radial.hpp"
#include <iostream>
#include <iomanip>
struct Forms{R incoming=0,total=0,horizon=0;};
Forms at(R a,R Q,int m,int hi,R w,int drop){
 Sys<C> s(a,Q,m,w,1,hi);
 Mat<C> D,J; s.maps(D,J);
 int n=s.n1+s.n2;
 Mat<C> S(n,n);
 auto ell=[&](int i){return i<s.n2?s.L2[i]:s.L1[i-s.n2];};
 auto wt=[&](int i){return i<s.n2?R(.25):Q*Q;};
 for(int j=0;j<n;j++)
   for(int k=0;k<n;k++)
     if(k<s.n2 && j<s.n2) S(k,j)=s.U2[j*s.n2+k]*2;
     else if(k>=s.n2 && j>=s.n2) S(k,j)=s.U1[(j-s.n2)*s.n1+k-s.n2]/Q;
 auto Y=s.solve(J,S);
 R d=s.d.real(),A=s.Ap.real(),H=s.Am.real(),p=w-m*a/H,q=w-m*a/A;
 R thermal=-1/std::expm1(-2*PI*p*H/d);
 R pre=w*w*w*H/(4*PI*PI*d*d),f=pre/(H*(d*d+H*H*p*p)),g=pre*p/q*thermal/(A*(d*d+A*A*q*q));
 Forms val;
 int cut=std::max(std::abs(m),hi-drop);
 for(int j=0;j<n;j++)for(int i=0;i<n;i++){
   C z=0,y=0;
   for(int k=0;k<n;k++){
     C t=D(i,k)*Y(k,j);
     z+=t;if(ell(k)<=cut)y+=t;
   }
   R v=wt(i)*(f*std::norm(z)-g*std::norm(Y(i,j)));
   val.total+=v;
   if(ell(j)<=cut)val.incoming+=v;
   val.horizon+=wt(i)*(f*std::real(std::conj(y)*z)-(ell(i)<=cut?g*std::norm(Y(i,j)):0));
 }
 return val;
}
int main(int argc,char**argv){
 if(argc<9)return 2;
 R a=atof(argv[1]),Q=atof(argv[2]),d=std::sqrt(1-Q*Q-a*a),H=2*(1-d)-Q*Q,A=H+4*d,k=d/H;
 int mm=atoi(argv[3]),N=atoi(argv[4]),extra=atoi(argv[5]),maxL=atoi(argv[6]),drop=atoi(argv[7]),digits=atoi(argv[8]);
 RM x,wt;gl(N,x,wt);Forms all;
 for(int m=-mm;m<=mm;m++){
   R end=std::max(0.,m*a/H)+5*k;
   RM t={0,end};
   for(R u=.11;u<end;u+=.11)t.push_back(u);
   if(m>0){t.push_back(m*a/A);t.push_back(m*a/H);}
   std::sort(t.begin(),t.end());
   Forms part;
   for(int j=1;j<t.size();j++)if(t[j]-t[j-1]>1.e-10)for(int i=0;i<N;i++){
     R w=(t[j]+t[j-1]+(t[j]-t[j-1])*x[i])/2, weight=(t[j]-t[j-1])*wt[i]/2;
     int hi=std::min(maxL,int(std::ceil(std::max(R(std::abs(m)),(5.2-Q*Q)*w)))+extra);
     R rate=-std::log10(w*d);
     if(rate>.6)hi=std::min(hi,int(digits/rate)-1);
     hi=std::max(std::max(3,std::abs(m)+1),hi);
     auto p=at(a,Q,m,hi,w,drop);
     part.total+=p.total*weight;part.horizon+=p.horizon*weight;part.incoming+=p.incoming*weight;
   }
   all.total+=part.total;all.incoming+=part.incoming;all.horizon+=part.horizon;
 }
 std::cout<<std::setprecision(12)<<a<<" "<<Q<<" "<<mm<<" "<<N<<" "<<extra<<" "<<maxL<<" "<<drop<<" "<<digits<<" all "<<all.total<<" incoming "<<all.incoming<<" horizon "<<all.horizon<<std::endl;
}
