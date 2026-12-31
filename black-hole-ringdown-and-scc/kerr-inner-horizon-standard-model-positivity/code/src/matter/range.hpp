#pragma once
#include "pricing.hpp"
#include <flint/arb_mat.h>
struct Matrix{
 arb_mat_t x;
 Matrix(int n,int m){arb_mat_init(x,n,m);}
 Matrix(const Matrix&)=delete;
 ~Matrix(){arb_mat_clear(x);}
 arb_ptr at(int i,int j){return arb_mat_entry(x,i,j);}
 void set(int i,int j,const B&v){arb_set(at(i,j),v.x);}
 B get(int i,int j){B v;arb_set(v.x,at(i,j));return v;}
 void product(Matrix&a,Matrix&b){arb_mat_mul(x,a.x,b.x,bits);}
};
struct Model{
 int a,b,M,L,lo,hi,order,n=1,h=1;
 B err;
 vector<array<int,2>> ij;
 BS val;
};
vector<Model> models;
void load(string name){
 ifstream in("data/"+name+".inc");require(bool(in));
 int a,b,M,L,l,h,n,N;string v;
 while(in>>a>>b>>M>>L>>l>>h>>n>>v>>N){
  Model p{a,b,M,L,l,h,n};p.err=decimal(v.c_str());
  for(int j=0;j<N;j++){
   int x,y;in>>x>>y>>v;require(bool(in));
   p.n=max(p.n,x+1);p.h=max(p.h,y+1);
   p.ij.push_back({x,y});p.val.push_back(decimal(v.c_str())/decimal("1e15"));
  }
  models.push_back(move(p));
 }
}
using Mat=vector<BS>;
Mat shortForm(int n,B c,B r,int P){
 Mat A(n,BS(P));A[0][0]=1;
 if(n>1){A[1][0]=c;A[1][1]=r;}
 for(int j=2;j<n;j++)for(int i=0;i<min(j+1,P);i++)
  A[j][i]=2*(c*A[j-1][i]+(i?r*A[j-1][i-1]:B()))-A[j-2][i];
 return A;
}
BS markov(int n,int p,int count){
 BS A(n);
 for(int j=p;j<n;j++){
  B z=1;
  for(int k=0;k<p;k++)z=z*(j*j-k*k)/((2*k+1)*(k+1)*count);
  A[j]=upper(z);
 }
 return A;
}
Mat ranges(const Model&v,int count,int first,int end,int step,int P,int Q){
 int n=v.n,h=v.h,nz=(end-first)/step;
 require(first==v.a&&end==v.b&&nz*step==end-first);
 Matrix coef(n,h),z(nz*P,n),c(nz*P,h),t(h,count*Q);
 BS dx=markov(n,P,nz),dy=markov(h,Q,count); B err=v.err;
 for(size_t j=0;j<v.val.size();j++){
  auto [x,y]=v.ij[j];if(dx[x]+dy[y]+dx[x]*dy[y]>B(1)/2){err=err+bound(v.val[j]);continue;} coef.set(x,y,v.val[j]);
  err=err+bound(v.val[j])*(dx[x]+dy[y]+dx[x]*dy[y]);
 }
 for(int j=0;j<nz;j++){
  Mat f=shortForm(n,B(2*j+1-nz)/nz,B(1)/nz,P);
  for(int i=0;i<n;i++)for(int a=0;a<min(i+1,P);a++)z.set(j*P+a,i,f[i][a]);
 }
 c.product(z,coef);
 for(int j=0;j<count;j++){
  Mat f=shortForm(h,B(2*j+1-count)/count,B(1)/count,Q);
  for(int i=0;i<h;i++)for(int a=0;a<min(i+1,Q);a++)t.set(i,j*Q+a,f[i][a]);
 }
 Mat ret(nz,BS(count));
 for(int h0=0;h0<nz;h0+=5){
  int w=min(5,nz-h0);
  Matrix cc(w*P,h),d(w*P,count*Q);
  for(int r=0;r<w*P;r++)for(int j=0;j<h;j++)cc.set(r,j,c.get(h0*P+r,j));
  d.product(cc,t);
  for(int i=h0;i<h0+w;i++)for(int j=0;j<count;j++){
  B rad=err;
  for(int r=0;r<P;r++)for(int s=0;s<Q;s++)if(r||s)
    arb_add_error(rad.x,d.at((i-h0)*P+r,j*Q+s));
  ret[i][j]=inflate(d.get((i-h0)*P,j*Q),bound(rad));
 }
 }
 return ret;
}
B link(B j,B m){return sqrt((j*j-sqr(sp()))*(j*j-m*m)/(j*j*(4*j*j-1)));}
BS basis(int M,int N,B x){
 int l=max(spin2,abs(M)),a=abs(M+spin2)/2,b=abs(M-spin2)/2;
 B m=half(M),fac=half(l+1),j=half(l);
 for(int i=1;i<=a;i++)fac=fac*(b+i)/i;
 BS v(N);v[0]=sqrt(fac*powi((1-x)/2,a)*powi((1+x)/2,b));
 B last;
 for(int i=1;i<N;i++,j=j+1){
  B next=link(j+1,m);v[i]=((x+sp()*m/(j*(j+1)))*v[i-1]-(i>1?last*v[i-2]:B()))/next;last=next;
 }
 return v;
}
// Table of angular enclosures on uniform c panels, shared by all spin cells.
struct Angles{
 int L,D;
 B c0,rc;
 Mat g;BS cap;
 Angles(Fit& f,int M,int lat,int nc,bool floor):L(lat),D(nc){
  c0=f.c0;rc=f.rc;
  int N=f.N;
  Matrix W(2*(L+1),N),U(N,D),F(2*(L+1),D);
  for(int j=0;j<=L;j++){
   B x=costurn(B(j)/(2*L));
   for(int k=0;k<2;k++){
    BS v=basis(M,N,k?-x:x);
    for(int i=0;i<N;i++)W.set(2*j+k,i,v[i]);
   }
  }
  BS cor(D);
  for(int j=0;j<D;j++){
   BS u(N);
   for(int i=0;i<N;i++){
    auto &v=f.V[i]; B p=val(v,B(2*j-D)/D),q=val(v,B(2*j+2-D)/D);
    B r;for(int a=1;a<int(v.size());a++)r=r+powi(B(a),4)*bound(v[a]);
    u[i]=inflate(hull(p,q),r/(2*D*D));
   }
   B h,d,s;
   for(int i=0;i<N;i++){
    U.set(i,j,u[i]);B l=half(max(spin2,abs(M)))+i;
    B t=sqrt(l+half(1))*bound(u[i]);
    B slope=sqrt((l*(l+1)-sqr(half(M)))/2);
    h=h+t;d=d+slope*t;s=s+l*slope*t;
   }
   cor[j]=4*(sqr(d)+s*h)*sqr(PI()/(2*L))/8+2*f.eps*(2*h+f.eps);
  }
  F.product(W,U);g.resize(D,BS(L+1));cap.resize(D);
  for(int i=0;i<D;i++)for(int j=0;j<=L;j++){
   B v=sqr(F.get(2*j,i))+sqr(F.get(2*j+1,i));
   g[i][j]=floor?lower(v-cor[i]):upper(v+cor[i]);
   cap[i]=large(cap[i],g[i][j]);
  }
 }
 pair<int,int> indices(B c){
  B x=((c-c0)/rc+1)*D/2;
  int l=clamp(int(lower(x).guess())-1,0,D-1),h=clamp(int(upper(x).guess())+1,0,D-1);
  while(l>0&&!(x>l))l--;
  while(h<D-1&&!(x<h+1))h++;
  while(l<h&&x>l+1)l++;
  while(h>l&&x<h)h--;
  return {l,h};
 }
 B boundG(B c){
  auto [l,h]=indices(c);B g0;
  for(int j=l;j<=h;j++)g0=large(g0,cap[j]);
  return g0;
 }
};
