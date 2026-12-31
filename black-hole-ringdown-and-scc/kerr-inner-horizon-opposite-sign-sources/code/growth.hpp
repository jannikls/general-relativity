#pragma once
#include "vertical.hpp"
#include <map>
struct Mesh{
 int n; B dx,H;
 struct Node {C z,z2,p,q;B Dp,Dq;};
 vector<Node> nodes;
 Mesh(int h,int N):n(N),dx(2*PI()/n),H(cosh(B(h)/1000)){
  B sh=sinh(B(h)/1000);
  for(int j=0;j<n;j++){
   B u,v;arb_sin_cos_pi(u.x,v.x,(B(2*j)/n).x,bits);
   C z(H*v,sh*u);
   B next;arb_cos_pi(next.x,(B(2*(j+1))/n).x,bits);
   // |1 +/- z|=cosh(height) +/- cos x
   nodes.push_back({z,sqr(z),1/(2*(1-z)),1/(2*(1+z)),
     (2+H)/(2*sqr(H-large(v,next))),(2+H)/(2*sqr(H+small(v,next)))});
  }
 }
};
const Mesh& grid(int h,int n){
 thread_local map<pair<int,int>,Mesh> table;
 auto key=make_pair(h,n);auto it=table.find(key);
 if(it==table.end())it=table.emplace(key,Mesh(h,n)).first;
 return it->second;
}
struct Pot{
 B b0,b2,x,u;C b1,p,q;
 Pot(const Kerr&k,B w,B e,B eps):u(eps){
  B a=k.a,d=k.d,sigma=(2*w-a)/d;
  x=PI()*(sigma+2*w);
  b0=7*sqr(w)-e-sqr(u)/4;b2=sqr(d*w);
  b1=4*d*w*C(w,u);
  p=sqr(C(sigma+2*w,-2*u))+sqr(u)/4;
  q=sqr(C(sigma-2*w,2*u))+sqr(u)/4;
 }
 C eval(const Mesh::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
// Certified upper bound for (G-X)/m. A is positive, continuous,
// piecewise affine in angle, frozen across all parameter corners.
// E follows a lower and upper line in w, indexed by endpoint.
B growth(const Kerr& k,int h,int N,B w0,B w1,B l0,B l1,B r0,B r1,B u0,B u1,bool wrong=false){
 const Mesh& g=grid(h,N);B H=g.H,dx=g.dx;
 vector<Pot> corners;
 for(int i=0;i<2;i++)for(int j=0;j<2;j++)for(int b=0;b<2;b++){
  if(j&&arb_equal(l0.x,r0.x)&&arb_equal(l1.x,r1.x))continue;
  if(b&&arb_equal(u0.x,u1.x))continue;
  if(i&&arb_equal(w0.x,w1.x)&&arb_equal(l0.x,l1.x)&&arb_equal(r0.x,r1.x))continue;
  corners.emplace_back(k,i?w1:w0,j?(i?r1:r0):(i?l1:l0),b?u1:u0);
 }
 int n=corners.size();
 Pot centerV(k,(w0+w1)/2,(l0+l1+r0+r1)/4,(u0+u1)/2);
 B a=k.a,d=k.d;
 // Linear interpolation error in w and u, including the poles.
 B err=sqr(w1-w0)/4*(7+4*d*H+sqr(d*H)+(sqr(2/d+2)+sqr(2/d-2))/(2*(H-1)))+
  sqr(u1-u0)/4*(B(1)/4+B(15)/(4*(H-1)));
 BS A(N),M(n),P(n),Q(n),sum(n);
 for(int j=0;j<n;j++){
  const auto&t=corners[j];
  M[j]=bound(t.b1)*H+t.b2*(4*sqr(H)-2);P[j]=bound(t.p);Q[j]=bound(t.q);
 }
 for(int j=0;j<N;j++){
  B f=mag(centerV.eval(g.nodes[j]));
  A[j]=realball(sqrt(max(.002,f.guess())));
  require(A[j]>0);
 }
 BS vals(n*N);
 for(int i=0;i<N;i++)for(int j=0;j<n;j++){
  C v=corners[j].eval(g.nodes[i]);
  vals[i*n+j]=norm(sqr(A[i])+(wrong?-v:v));
 }
 B R;
 for(int i=0;i<N;i++){
  int z=(i+1)%N;B amin=small(A[i],A[z]),dp=(A[z]-A[i])/dx,diff=bound(A[z]-A[i]);
  B s=sqr(dp);
  R=R+dx/(2*amin);
  const auto&t=g.nodes[i];
  for(int j=0;j<n;j++){
   B der=s*sqr(corners[j].u);
   B U=sqrt(upper(vals[i*n+j]+der))/(2*A[i]),V=sqrt(upper(vals[z*n+j]+der))/(2*A[z]);
   B curv=M[j]+P[j]*t.Dp+Q[j]*t.Dq+2*s;
   // For the denominator correction U,V are upper endpoints treated as constants.
   sum[j]=sum[j]+dx*((U+V)/2+(diff*bound(U-V)/6+sqr(dx)*curv/24)/amin);
  }
 }
 B maxG=sum[0]-corners[0].x;
 for(int j=1;j<n;j++)maxG=large(maxG,sum[j]-corners[j].x);
 return upper(maxG+err*R);
}
