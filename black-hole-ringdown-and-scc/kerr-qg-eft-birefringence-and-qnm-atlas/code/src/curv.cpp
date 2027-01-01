// Pointwise Frechet derivatives in t,r,cos(theta),phi. See calculate.py for layout.
#include <complex>
#include <cmath>
using Z=std::complex<double>;
#define I4(i) for(int i=0;i<4;i++)
#define I6(i) for(int i=0;i<6;i++)
// independent square-zero tags u,v
struct B {
 Z o,u,v,w;
 B(Z a=0.,Z b=0.,Z c=0.,Z d=0.):o(a),u(b),v(c),w(d){}
 B operator+(B b)const{return {o+b.o,u+b.u,v+b.v,w+b.w};}
 B operator-(B b)const{return {o-b.o,u-b.u,v-b.v,w-b.w};}
 B operator*(B b)const{return {o*b.o,u*b.o+o*b.u,v*b.o+o*b.v,w*b.o+o*b.w+u*b.v+v*b.u};}
 B operator*(Z b)const{return {o*b,u*b,v*b,w*b};}
 void operator+=(B b){*this=*this+b;}
};
int l[6]={0,0,0,1,1,2},r[6]={1,2,3,2,3,3},par[6]={1,-1,1,1,-1,1};
template<class T> void product(T a[6][6],T b[6][6],T c[6][6]){
 I6(i) I6(j) {T s{};I6(k) s+=a[i][k]*b[k][j];c[i][j]=s;}
}
B trace(B a[6][6], B b[6][6]){
 B s; I6(i) I6(j) s+=a[i][j]*b[j][i];return s;
}
using J=Z[6][4][4]; // value, dr, dx, drr, drx, dxx (actual derivatives)
struct Metric{
 Z g[4][4],C[4][4][4],L[6][6];
 void init(const J &f,Z t,Z p){
  Z dv[4]={t,1.,1.,p}; int id[4]={0,1,2,0};
  auto d=[&](int a,int b,int c){return f[id[c]][a][b]*dv[c];};
  auto dd=[&](int a,int b,int c,int e){
   int i=id[c],j=id[e];return f[i*j==0?i+j:i+j+1][a][b]*dv[c]*dv[e];};
  I4(a)I4(b){g[a][b]=f[0][a][b]; I4(c)C[a][b][c]=(d(a,b,c)+d(a,c,b)-d(b,c,a))*0.5;}
  I6(i)I6(j){int a=l[i],b=r[i],c=l[j],e=r[j];
    L[i][j]=(dd(a,e,b,c)+dd(b,c,a,e)-dd(b,e,a,c)-dd(a,c,b,e))*0.5;}
 }
};
using Mat=Z[4][4];
void sandwich(const Mat &g,const Mat &h,const Mat &q,Mat &o){
 Mat x={};I4(i)I4(j)I4(k)x[i][j]+=g[i][k]*h[k][j];
 I4(i)I4(j){o[i][j]=0.;I4(k)o[i][j]-=x[i][k]*q[k][j];}
}
void compute(const J &g,const Mat &inv,Z S,const J &h,const J &k,Z t,Z p,Z *out){
 Metric d,a,b; d.init(g,0.,0.);a.init(h,t,p);b.init(k,-t,-p);
 Mat U,V,W,F;
 sandwich(inv,a.g,inv,U);sandwich(inv,b.g,inv,V);
 sandwich(U,b.g,inv,W);sandwich(V,a.g,inv,F);
 B q[4][4];Z tu{},tv{},tw{};
 I4(i)I4(j){
  q[i][j]={inv[i][j],U[i][j],V[i][j],W[i][j]+F[i][j]};
  tu+=inv[i][j]*a.g[i][j];tv+=inv[i][j]*b.g[i][j];tw+=U[i][j]*b.g[i][j];
 }
 B vol=B(1.,tu*.5,tv*.5,tu*tv*.25+tw*.5)*S;
 B den=B(1.,-tu*.5,-tv*.5,tu*tv*.25-tw*.5)*(1./S);
 B gl[4][4][4],gu[4][4][4];
 I4(i)I4(j)I4(m)gl[i][j][m]={d.C[i][j][m],a.C[i][j][m],b.C[i][j][m]};
 I4(i)I4(j)I4(m)I4(n)gu[i][j][m]+=q[i][n]*gl[n][j][m];
 B R[6][6],Q[6][6],D[6][6],M[6][6],M2[6][6],Ric[4][4];
 I6(i)I6(j){
  int A=l[i],B1=r[i],C=l[j],E=r[j];
  B y(d.L[i][j],a.L[i][j],b.L[i][j]);
  I4(m)y+=gl[m][A][E]*gu[m][B1][C]-gl[m][A][C]*gu[m][B1][E];
  R[i][j]=y; D[5-i][j]=den*y*Z(par[i]);
  Q[i][j]=q[A][C]*q[B1][E]-q[A][E]*q[B1][C];
  Ric[B1][E]+=y*q[A][C]; Ric[A][E]+=B()-y*q[B1][C];
  Ric[B1][C]+=B()-y*q[A][E]; Ric[A][C]+=y*q[B1][E];
 }
 product(Q,R,M); product(M,M,M2);
 B scalar;I4(i)I4(j)scalar+=q[i][j]*Ric[i][j];
 B A=trace(M,M)*4.,H=trace(M,D)*4.;
 // on linearized vacuum fields only, cubic trace projection contributes -R_uv I0/2
 out[0]=(vol*scalar).w;
 out[1]=(vol*(trace(M2,M)*8.-scalar*A*.5)).w;
 out[2]=(vol*(trace(M2,D)*8.-scalar*H*.5)).w;
 out[3]=(vol*A*A).w;out[4]=(vol*H*H).w;out[5]=(vol*A*H).w;
 out[6]=A.o;out[7]=H.o;
 Mat T;double err=0.,size=0.;
 I4(i)I4(j){
  T[i][j]=Ric[i][j].w-g[0][i][j]*scalar.w*.5;
  err=std::max(err,std::abs(Ric[i][j].u));
  for(int m=0;m<6;m++)size=std::max(size,std::abs(h[m][i][j]));
 }
 out[8]=err/(size+1.e-100);
 // -sqrt(-g) delta12 G^ij
 Mat Z0;sandwich(inv,T,inv,Z0);I4(i)I4(j)out[9+4*i+j]=S*Z0[i][j];
}
// linearized covariant Einstein tensor, used both for the stationary BVP and for the norm
void linear(Metric &d,const Mat &inv,const J &h,Z t,Z p,Mat &out){
 Metric a;a.init(h,t,p); Mat U,ric={};sandwich(inv,a.g,inv,U);
 Z gu[4][4][4]={},du[4][4][4]={};
 I4(i)I4(j)I4(m)I4(n){
  gu[i][j][m]+=inv[i][n]*d.C[n][j][m];
  du[i][j][m]+=U[i][n]*d.C[n][j][m]+inv[i][n]*a.C[n][j][m];}
 I6(i)I6(j){
  int A=l[i],b=r[i],c=l[j],e=r[j];Z y=d.L[i][j],v=a.L[i][j];
  I4(m){
   y+=d.C[m][A][e]*gu[m][b][c]-d.C[m][A][c]*gu[m][b][e];
   v+=a.C[m][A][e]*gu[m][b][c]-a.C[m][A][c]*gu[m][b][e]+d.C[m][A][e]*du[m][b][c]-d.C[m][A][c]*du[m][b][e];}
  auto z=[&](int k,int n){return v*inv[k][n]+y*U[k][n];};
  ric[b][e]+=z(A,c);ric[A][e]-=z(b,c);ric[b][c]-=z(A,e);ric[A][c]+=z(b,e);
 }
 Z tr{};I4(i)I4(j) tr+=inv[i][j]*ric[i][j];I4(i)I4(j) out[i][j]=ric[i][j]-d.g[i][j]*tr*.5;
}
extern "C" void lin(int n,int m,const J*g,const Mat*inv,const J*h,const Z*freq,Mat*out){
 for(int i=0;i<n;i++){Metric d;d.init(g[i],0.,0.);for(int j=0;j<m;j++)linear(d,inv[i],h[i*m+j],freq[0],freq[1],out[i*m+j]);}
}
extern "C" void both(int n,const J*g,const Mat*iv,const J*h,const J*k,const Z*ts,Z*out){
 for(int i=0;i<n;i++)compute(g[i],iv[i],ts[i+2],h[i],k[i],ts[0],ts[1],out+25*i);
}
