#include <cmath>
#include <vector>
struct Term {int a,b,c; double s;};
extern "C" double run(int n,int K,int nr,double *g,double *w,double *v,double *dv){
 int L=2*K+1,M=4*K+1,A=L*L,C=M*M;
 std::vector<Term> ops;
 std::vector<int> ci(A);
 for(int a=0;a<A;a++){
  int i=a/L-K,j=a%L-K;
  ci[a]=(i+2*K)*M+j+2*K;
  for(int b=0;b<A;b++){
   int k=b/L-K,l=b%L-K,d=i*l-j*k;
   if(d%n) ops.push_back({a,b,(i+k+2*K)*M+j+l+2*K,2*sin(M_PI*d/n)});
  }
 }
 double tot=0;
 std::vector<double> tmp(3*C);
 for(int t=0;t<nr;t++){
  std::fill(tmp.begin(),tmp.end(),0.);
  double *h=v+t*3*A,*x=h+A,*y=x+A,*dh=dv+t*3*A,*dx=dh+A,*dy=dx+A;
  double *p=tmp.data(),*q=p+C,*f=q+C;
  for(int a=0;a<A;a++){
   int c=ci[a]; double u=g[a],z=g[a+A];
   p[c]=u*h[a]; q[c]=z*h[a]; f[c]=z*x[a]-u*y[a];
  }
  for(auto [a,b,c,s]:ops){
   p[c]-=s*x[a]*h[b]; q[c]-=s*y[a]*h[b]; f[c]+=s*x[a]*y[b];
  }
  for(int c=0;c<C;c++){
   tot+=w[t]*(p[c]*p[c]+q[c]*q[c])+w[nr+t]*f[c]*f[c];
   p[c]*=2*w[t]; q[c]*=2*w[t]; f[c]*=2*w[t+nr];
  }
  for(int a=0;a<A;a++){
   int c=ci[a]; double u=g[a],z=g[a+A];
   dh[a]=u*p[c]+z*q[c];dx[a]=z*f[c];dy[a]=-u*f[c];
  }
  for(auto [a,b,c,s]:ops){
   dx[a]+=s*(f[c]*y[b]-p[c]*h[b]); dy[a]-=s*q[c]*h[b]; dy[b]+=s*f[c]*x[a];
   dh[b]-=s*(p[c]*x[a]+q[c]*y[a]);
  }
 }
 return tot;
}
