// Heat transport in shifted coordinates, with polynomial PDE, sparse packed indices.
// Coordinate order r,y,T,P. Reads the Cartan generator output, then integer points.
#include <gmpxx.h>
#include <vector>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <ctime>
#include <thread>
#include <mutex>
#include <sstream>
#include <algorithm>
using namespace std;
using Z=mpz_class;
const int N=20;
int pos[1<<20],unit[]={1,32,1024,32768};
vector<int> codes[N+1];
struct P{
 vector<pair<int,Z>> m;
 Z d=1;
 P()=default;
 P(int a,Z b){if(b!=0)m.emplace_back(a,b);}
 P grad(int i)const{
  P out; out.d=d;
  for(const auto &[idx,v]:m)if(int e=(idx/unit[i])&31)out.m.emplace_back(idx-unit[i],e*v);
  return out;
 }
 Z z()const{assert(d==1);return m.empty()?Z(0):m.front().second;}
 mpq_class value()const{mpq_class q(m.empty()?Z(0):m.front().second,d);q.canonicalize();return q;}
};
using S=array<P,N+1>;
struct Sum{
 int n;
 vector<Z> a;
 Z den=1;
 Sum(int i):n(i),a(codes[i].size()){}
 Z multiplier(const Z& d,int k){
  if(den==d)return Z(k);
  Z q=lcm(den,d),r=k*(q/d);
  if(q!=den){Z v=q/den; for(auto& x:a)if(x!=0)x*=v; den=q;}
  return r;
 }
 void add(const P& p,int k=1){
  if(p.m.empty()||!k)return;
  Z f=multiplier(p.d,k);
  for(auto& [x,c]:p.m)a[pos[x]]+=f*c;
 }
 void pairup(const P& u,const P& v,int k=1){
  if(u.m.empty()||v.m.empty()||!k)return;
  if(u.m.size()>v.m.size()){pairup(v,u,k);return;}
  Z f=multiplier(u.d*v.d,k),b;
  for(auto& [x,c]:u.m){
   b=f*c;
   for(auto& [y,e]:v.m)
    mpz_addmul(a[pos[x+y]].get_mpz_t(),b.get_mpz_t(),e.get_mpz_t());
  }
 }
 void conv(const S& p,const S& q,int k=1,int lo=0,int hi=N){
  for(int j=lo;j<=min(hi,n);++j)pairup(p[j],q[n-j],k);
 }
 P finish(Z divisor=1){
  P p;
  den*=divisor;assert(den!=0);
  Z h=abs(den);
  for(auto& x:a)if(h!=1)h=gcd(h,x);
  if(den<0)h=-h;
  p.d=den/h;
  for(unsigned j=0;j<a.size();j++)if(a[j]!=0){
   if(h!=1)a[j]/=h;
   p.m.emplace_back(codes[n][j],move(a[j]));
  }
  return p;
 }
};
S mul(const S& a,const S& b){
 S out;
 for(int k=0;k<=N;k++){Sum w(k);w.conv(a,b);out[k]=w.finish();}
 return out;
}
S load(ifstream& in,int r,int y){
 int count;in>>count;assert(in);
 S s;
 vector<Sum> pieces;
 for(int k=0;k<=N;k++)pieces.emplace_back(k);
 for(int z=0;z<count;z++){
  int i,j;long t;in>>i>>j>>t;
  // translate by repeated multiplication by x_i + base_i
  S q;q[0]=P(0,t);
  for(int a=0;a<i+j;a++){
   int idx=a<i?0:1;
   for(int b=a+1;b>=0;--b){
    Sum v(b);v.add(q[b],idx?y:r);
    if(b)v.pairup(P(unit[idx],1),q[b-1]);
    q[b]=v.finish();
   }
  }
  for(int k=0;k<=i+j;k++)pieces[k].add(q[k]);
 }
 for(int k=0;k<=N;k++)s[k]=pieces[k].finish();
 return s;
}
int main(int argc,char** argv){
 for(int i=0;i<=N;i++)for(int j=0;j+i<=N;j++)for(int a=0;a+j+i<=N;a++)for(int b=0;b+a+j+i<=N;b++){
  int v=i+32*j+1024*a+32768*b;
  auto& l=codes[i+j+a+b];pos[v]=l.size();l.push_back(v);
 }
 int limit=argc>1?2*stoi(argv[1]):18;
 assert(limit>=4&&limit<=18);
 mutex io;
 auto worker=[&](){
 while(true){
  int r,y;
  {lock_guard<mutex> l(io); if(!(cin>>r>>y))return;}
  ostringstream row;
  auto tic=clock();
  ifstream f("shifted");
  auto read=[&](){return load(f,r,y);};
  Sum initial(2);
  for(int i:unit)for(int j:unit)initial.add(P(i+j,read()[0].z()));
  S sig,H; sig[2]=initial.finish(2*read()[0].z()); H=read();
  Z h=H[0].z();
  array<S,16> G;for(auto& x:G)x=read();
  array<S,4> d,F;
  // F=G dsigma, G=H g^{-1}. Update F by scattering each new homogeneous layer.
  for(int k=2;k<=limit+2;k++){
   if(k>2){
    Sum w(k); w.conv(H,sig,2);
    for(int i=0;i<4;i++)w.conv(d[i],F[i],-1);
    sig[k]=w.finish(2*(k-1)*h);
   }
   for(int i=0;i<4;i++)d[i][k-1]=sig[k].grad(i);
   for(int j=k-1;j<=min(k+1,limit+1);j++)for(int i=0;i<4;i++){
    Sum w(j);w.add(F[i][j]);
    for(int b=0;b<4;b++)w.pairup(G[i*4+b][j-k+1],d[b][k-1]);
    F[i][j]=w.finish();
   }
  }
  row<<r<<" "<<y;
  // For scalars G: Hess(sigma) + div(G) dsigma = div(F).
  S div;
  for(int k=0;k<=limit;k++){
   Sum w(k);for(int i=0;i<4;i++)w.add(F[i][k+1].grad(i));
   div[k]=w.finish();
  }
  assert(div[0].z()==4*h);
  for(int rank:{1,4,4}){
   const int count=rank*rank;
   S factor=read(),W=mul(factor,H);
   Z pivot=2*W[0].z();
   vector<S> op(5*count),potential(count),principal(16),flow(4);
   for(auto& x:op)x=read();
   for(int i=0;i<16;i++)principal[i]=mul(factor,G[i]);
   for(int i=0;i<4;i++)flow[i]=mul(factor,F[i]);
   S ds;
   for(int k=0;k<=limit;k++){
    Sum w(k);
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int l=0;l<=min(2,k);l++)
     w.pairup(G[4*i+j][l],d[j][k-l+1].grad(i));
    w.add(H[k],-4);ds[k]=w.finish();
   }
   S zero=mul(factor,ds);
   for(int e=0;e<count;e++)for(int k=1;k<=limit;k++){
    Sum w(k);if(e%(rank+1)==0)w.add(zero[k]);
    for(int i=0;i<4;i++)w.conv(op[i*count+e],d[i]);
    potential[e][k]=w.finish();
   }
   // Propagate one source polarization at a time, obtaining the diagonal.
   vector<mpq_class> traces(limit/2+1);
   for(int col=0;col<rank;col++){
    vector<S> prior(rank);
    for(int n=0;n<=limit/2;n++){
     vector<S> curr(rank);
     curr[col][0]=P(0,n==0);
     for(int k=(n==0);k<=limit-2*n;k++)for(int i=0;i<rank;i++){
      Sum w(k);
      for(int l=1;l<=k;l++){
       w.pairup(W[l],curr[i][k-l],-2*n);
       for(int j=0;j<4;j++)w.pairup(flow[j][l+1],curr[i][k-l].grad(j),-2);
       for(int b=0;b<rank;b++)w.pairup(potential[i*rank+b][l],curr[b][k-l],-1);
      }
      if(n){
       for(int a=0;a<4;a++)for(int b=a;b<4;b++)for(int l=0;l<=k;l++){
        auto& m=principal[4*a+b][l];if(!m.m.empty())w.pairup(m,prior[i][k+2-l].grad(a).grad(b),a==b?2:4);
       }
       for(int b=0;b<rank;b++){
        int id=i*rank+b;
        w.conv(op[4*count+id],prior[b],2);
        for(int j=0;j<4;j++)for(int l=0;l<=k;l++){
         auto& m=op[j*count+id][l];if(!m.m.empty())w.pairup(m,prior[b][k+1-l].grad(j),2);
        }
       }
      }
      curr[i][k]=w.finish(pivot*(n+k));
     }
     traces[n]+=curr[col][0].value();prior.swap(curr);
    }
   }
   for(auto& x:traces)row<<" "<<x;
  }
  lock_guard<mutex> l(io);cout<<row.str()<<endl;
  cerr<<"point "<<r<<" "<<y<<" seconds "<<double(clock()-tic)/CLOCKS_PER_SEC<<endl;
 }
 };
 if(argc>2){thread second(worker); worker(); second.join();}
 else worker();
}
