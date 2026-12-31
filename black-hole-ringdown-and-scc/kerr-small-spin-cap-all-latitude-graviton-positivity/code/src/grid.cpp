#include "grid.hpp"
using Vec=vector<A>;
struct Mat{
 arb_mat_t a;
 Mat(int m,int n){arb_mat_init(a,m,n);}
 ~Mat(){arb_mat_clear(a);}
 arb_ptr at(int i,int j){return arb_mat_entry(a,i,j);}
 void multiply(Mat&l,Mat&r){arb_mat_mul(a,l.a,r.a,prec);}
};
constexpr int N=22,H=N/2,K=96;
long nw[N],tailw[H];
A coeff(int i){
 A v=q(1,4);
 for(int j=1;j<i/2;j++)v=v*sq(q(2*j+1,2));
 if(i%2)v=v*(i/2+1);
 for(int j=1;j<=i;j++)v=v/j;
 return v;
}
const long unit=1L<<36;
using Wide=__int128;
struct Box{long v,e;};
int reflect(int i,int n){return i<0?-i:i>n?2*n-i:i;}
void along(vector<Box>&g,int n,int step,int count,int axis){
 parallel(count,[&](int line){
  int base=axis==0?line:axis==1?(line/(Zn+1))*(Y+1)*(Zn+1)+line%(Zn+1):ix(line/Y,line%Y,0);
  vector<Wide> z(n+N),a(n);
  for(int j=-H;j<=n+H-1;j++)z[j+H]=g[base+step*reflect(j,n)].v;
  for(int offset0=0;offset0<=(axis>0);offset0++)for(int offset1=0;offset1<=(axis>1);offset1++){
  vector<Wide> w(n);
  for(int j=-H;j<=n+H-1;j++)z[j+H]=g[base+step*reflect(j,n)+ix(offset0,offset1,0)].v;
  for(int r=1;r<N;r++){
   for(int i=0;i<=n+N-1-r;i++)z[i]=z[i+1]-z[i];
   if(r>1)for(int j=0;j<n;j++){
    Wide d=z[j+H-(r-1)/2];w[j]+=(d<0?-d:d)*nw[r];
   }
  }
  for(int j=0;j<n;j++)a[j]=max(a[j],w[j]);
  }
  for(int j=0;j<n;j++){
   for(int r=0;r<H;r++)a[j]+=(Wide)tailw[r]*(Wide(g[base+step*reflect(j-r,n)].e)+g[base+step*reflect(j+1+r,n)].e);
  }
  for(int j=0;j<n;j++){
   check(a[j]>=0 && a[j]/unit<(1L<<61),"error range");g[base+step*j].e=1+long(a[j]/unit);
  }
 });
}
int main(int argc,char**argv){
 init(argc,argv);
 FILE*f=fopen(("nodes"+to_string(prec)).c_str(),"r");check(f,"no nodes");
 Vec v(P*T*B);A rad=0;
 for(auto&x:v){check(arb_load_file(x.a,f)==0,"read ball");rad=hi(rad,radius(x));x=mid(x);}fclose(f);
 A err0=rad*sqrt(A(8*P*T*B));
 auto dct=[](Mat&m,int n){
  for(int j=0;j<n;j++)for(int k=0;k<n;k++)arb_set(m.at(j,k),(cospi(q(j*(2*k+1),2*n))*(j?2:1)/n).a);
 };
 Mat cp(P,P),ct(T,T),cb(B,B);dct(cp,P);dct(ct,T);dct(cb,B);arb_mat_transpose(cb.a,cb.a);
 Vec c(K*T*B),drop(T);
 parallel(T,[&](int j){
  Mat a(P,B),b(P,B),d(P,B);
  for(int i=0;i<P;i++)for(int k=0;k<B;k++)arb_set(a.at(i,k),v[(i*T+j)*B+k].a);
  b.multiply(cp,a);d.multiply(b,cb);
  for(int i=0;i<P;i++)for(int k=0;k<B;k++){
   A z;arb_set(z.a,d.at(i,k));
   if(i<K)c[(i*T+j)*B+k]=z;else drop[j]=drop[j]+ab(z);
  }
 });
 v.clear();A e=0;for(auto&r:drop)e=hi(e,r);err0=err0+e*sqrt(A(2*T));
 parallel(K,[&](int i){
  Mat a(T,B),b(T,B);
  for(int j=0;j<T;j++)for(int k=0;k<B;k++)arb_set(a.at(j,k),c[(i*T+j)*B+k].a);
  b.multiply(ct,a);
  for(int j=0;j<T;j++)for(int k=0;k<B;k++)arb_set(c[(i*T+j)*B+k].a,b.at(j,k));
 });
 Vec dx(K),dy0(T),dz(B);
 for(int i=0;i<K;i++)for(int j=0;j<T;j++)for(int k=0;k<B;k++){
  A z=ab(c[(i*T+j)*B+k]);dx[i]=dx[i]+z;dy0[j]=dy0[j]+z;dz[k]=dz[k]+z;
 }
 auto smooth=[](const Vec&a,int n){
  A r=0;for(int j=1;j<(int)a.size();j++)r=r+a[j]*pow(pi()*j/n,N);
  return up(r*coeff(N));
 };
 A rx=smooth(dx,X),ry=smooth(dy0,Y),rz=smooth(dz,Zn);
 for(int i=2;i<N;i++)nw[i]=bound(coeff(i),36);
 tailw[0]=unit;A leb=2,ratio=1;
 for(int i=1;i<H;i++){
  ratio=ratio*(H-i)/(H+i);tailw[i]=bound(ratio/(2*i),36);leb=leb+2*dy(tailw[i],-36);
 }
 A uniform=err0+rz+leb*(ry+leb*rx)+pow(A(10),-7);
 printf("node truncation ");err0.print(8);printf(" derivatives ");rx.print(8);ry.print(8);rz.print(8);printf(" Lebesgue ");leb.print(8);printf(" uniform ");uniform.print(8);puts("");fflush(stdout);
 check(uniform<q(1,100000),"interpolation remainder");
 Mat mp(X+1,K),mt(Y+1,T),mb(B,Zn+1);
 for(int i=0;i<=X;i++)for(int j=0;j<K;j++)arb_set(mp.at(i,j),cospi(q((X-i)*j,X)).a);
 for(int i=0;i<=Y;i++)for(int j=0;j<T;j++)arb_set(mt.at(i,j),cospi(q((Y-i)*j,Y)).a);
 for(int i=0;i<=Zn;i++)for(int j=0;j<B;j++)arb_set(mb.at(j,i),cospi(q((Zn-i)*j,Zn)).a);
 Vec v2((X+1)*T*B);
 parallel(T,[&](int j){
  Mat a(K,B),b(X+1,B);
  for(int i=0;i<K;i++)for(int k=0;k<B;k++)arb_set(a.at(i,k),c[(i*T+j)*B+k].a);
  b.multiply(mp,a);
  for(int i=0;i<=X;i++)for(int k=0;k<B;k++)arb_set(v2[(i*T+j)*B+k].a,b.at(i,k));
 });
 vector<Box> g(ix(X,Y,Zn)+1);
 parallel(X+1,[&](int i){
  Mat a(T,B),b(Y+1,B),d(Y+1,Zn+1);
  for(int j=0;j<T;j++)for(int k=0;k<B;k++)arb_set(a.at(j,k),v2[(i*T+j)*B+k].a);
  b.multiply(mt,a);d.multiply(b,mb);
  for(int j=0;j<=Y;j++)for(int k=0;k<=Zn;k++){
   A z;arb_set(z.a,d.at(j,k));long l=-bound(-z),u=bound(z);check(u-l<=3,"vertex");
   g[ix(i,j,k)]={l,u-l};
  }
 });
 puts("vertices done");fflush(stdout);
 along(g,X,(Y+1)*(Zn+1),(Y+1)*(Zn+1),0);
 along(g,Y,Zn+1,X*(Zn+1),1);
 along(g,Zn,1,X*Y,2);
 vector<long> row(Zn);long addition=bound(uniform);
 f=fopen(gridName().c_str(),"wb");check(f,"output");long high=0;
 for(int i=0;i<X;i++)for(int j=0;j<Y;j++){
  for(int k=0;k<Zn;k++){
   long w=g[ix(i,j,k)].v;
   for(int a:{0,1})for(int b:{0,1})for(int s:{0,1})w=min(w,g[ix(i+a,j+b,k+s)].v);
   long charge=g[ix(i,j,k)].e+addition;high=max(high,charge);row[k]=w-charge;
  }
  check(fwrite(row.data(),sizeof(long),Zn,f)==Zn,"write");
 }
 check(fclose(f)==0,"close");
 printf("closed boxes %d max charge ",X*Y*Zn);dy(high).print();puts("");
}
