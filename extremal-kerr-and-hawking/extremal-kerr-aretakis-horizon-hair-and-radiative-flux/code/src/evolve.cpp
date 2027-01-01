// Axisymmetric Kerr Cauchy evolution by real Laplace inversion.
// Integrated Legendre tau pencil. GMP mpf (no interval claim).
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <climits>
#include <stdexcept>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <vector>
#include <thread>
#include <atomic>
#include <string>
using namespace std;
int integer(const char *arg){
 const char *end=arg+char_traits<char>::length(arg);
 int value;
 auto result=from_chars(arg,end,value);
 if(result.ec!=errc{} || result.ptr!=end)throw invalid_argument("integer argument");
 return value;
}
bool grid_ok(int n,int d,int bits){
 return n>=16 && d>=1 && d<=20000 && bits>0 && bits<=INT_MAX/2
        && (n+1LL)*d*(8*d+5)<=INT_MAX;
}
using R=mpf_class;
using V=vector<R>;
using P=map<int,R>;
P scale(P a,const R& c){ for(auto& q:a) q.second*=c; return a; }
void add(P& a,const P& b,const R& c=1){ for(auto& q:b)a[q.first]+=q.second*c; }
P J(const P& a){
 P b;
 for(auto& [n,u]:a){
  R t=u/(4*n+2); b[n+1]+=t; if(n)b[n-1]-=t;
 }
 return b;
}
P y(const P& a){
 P b;
 for(auto& [n,u]:a){
  R t=u/(4*n+2); b[n]+=u/2; b[n+1]+=(n+1)*t; if(n)b[n-1]+=n*t;
 }
 return b;
}
P poly(const P& a,initializer_list<int> co){
 P b; for(auto i=co.end();i!=co.begin();){ b=y(b);add(b,a,*--i); }return b;
}
struct Band {
 int m,l,u,w; V a;
 Band(int m,int d):m(m),l(2*d+2),u(6*d+2),w(l+u+1),a(m*w){}
 R& at(int i,int j){
  if(i<0||i>=m||j<0||j>=m||i-j>l||j-i>u)throw out_of_range("band");
  return a[i*w+(j-i+l)];
 }
 void put(const P& p,int i,int j,int d,const R& v=1){
  for(auto& [k,c]:p)if(k>=2&&(k-2)*d+i<m) at((k-2)*d+i,j)+=c*v;
 }
 V mul(const V& b) {
  V v(m); for(int i=0;i<m;i++)for(int j=max(i-l,0);j<min(i+u+1,m);j++) v[i]+=at(i,j)*b[j]; return v;
 }
 void solve(V& b){
  for(int i=0;i<m;i++){
   if(at(i,i)==0)throw runtime_error("pivot");
   R inv=1/at(i,i);
   for(int k=i+1;k<min(i+l+1,m);k++){
    if(at(k,i)==0) continue;
    R t=at(k,i)*inv; b[k]-=t*b[i];
    for(int j=i+1;j<min(i+u+1,m);j++)at(k,j)-=t*at(i,j);
   }
  }
  for(int i=m-1;i>=0;i--){
   for(int j=i+1;j<min(i+u+1,m);j++) b[i]-=at(i,j)*b[j];
   b[i]/=at(i,i);
  }
 }
};
R z(int l){ R a=R((l+1)*(l+1)-4)/((2*l+1)*(2*l+3)); return sqrt(a); }
struct Pencil{
 int m,d;
 Band A,B,C; V a,b,total;
 Pencil(int n,int d):m((n+1)*d),d(d),A(m,d),B(m,d),C(m,d),total(d){
  for(int k=0;k<=n;k++){
   P e{{k,1}},j2=J(J(e));
   // J^2(a u'' + b u' + c u) = a u + J((b-2a')u) + J^2((c-b'+a'')u)
   P cr=poly(e,{0,0,1,-2,1});
   add(cr,J(poly(e,{0,2,2,-4})));
   add(cr,J(J(poly(e,{0,2,2}))));
   P br=J(poly(e,{2,0,-14,8})); add(br,J(J(poly(e,{8,-2,-12}))));
   P ar=J(J(poly(e,{-16,-24,16})));
   for(int i=0;i<d;i++){
    int l=i+2,t=k*d+i;
    A.put(ar,i,t,d); B.put(br,i,t,d); C.put(cr,i,t,d);
    C.put(j2,i,t,d,2-l*(l+1));
    A.put(j2,i,t,d,1-z(l)*z(l)-z(l-1)*z(l-1));
    if(i+1<d){ B.put(j2,i,t+1,d,4*z(l));B.put(j2,i+1,t,d,-4*z(l)); }
    if(i+2<d){ R v=z(l)*z(l+1);A.put(j2,i,t+2,d,v);A.put(j2,i+2,t,d,v); }
   }
  }
  P f{{0,1}}; for(int i=0;i<6;i++) f=y(f);f=poly(f,{3,-2});
  V v(m);for(auto& [k,c]:f)v[k*d]=c;
  a=A.mul(v); b=B.mul(v);
  // Zero-frequency horizon row, C(1)=-diag(l(l+1)-2)
  total[0]=R(26)/4; if(d>1)total[1]=4*z(2)/10;
 }
 V transfer(const R& s)const{
  Band L=C; V rhs=b;
  for(size_t j=0;j<L.a.size();j++) L.a[j]+=s*(B.a[j]+s*A.a[j]);
  for(int i=0;i<m;i++)rhs[i]+=s*a[i];
  L.solve(rhs);
  V ret(2*d);
  for(int i=0;i<m;i++)ret[i%d]+=rhs[i];
  for(int i=0;i<d;i++)ret[d+i]=(total[i]-ret[i])/s;
  return ret;
 }
};
mpz_class fac(int k){mpz_class v;mpz_fac_ui(v.get_mpz_t(),k);return v;}
V weights(int n){
 V w(n+1); int m=n/2;
 for(int k=1;k<=n;k++){
  mpq_class a=0;
  for(int j=(k+1)/2;j<=min(m,k);j++){
   mpz_class p;mpz_ui_pow_ui(p.get_mpz_t(),j,m);
   mpq_class b(p*fac(2*j),fac(m-j)*fac(j)*fac(j-1)*fac(k-j)*fac(2*j-k));b.canonicalize();a+=b;
  }
  if((m+k)%2)a=-a;
  w[k]=a;
 }
 return w;
}
int main(int argc,char **argv){
 if(argc<7){cerr<<"N modes bits order workers t ...\n";return 1;}
 int n=integer(argv[1]),d=integer(argv[2]),bits=integer(argv[3]),K=integer(argv[4]),p=integer(argv[5]);
 if(!grid_ok(n,d,bits)||K<18||K%2||p<1||p>4||bits<=3LL*K+80){
  cerr<<"invalid inversion parameters\n";return 2;
 }
 mpf_set_default_prec(bits);
 R ln2=0,v=R(1)/3;for(int j=1;j<2*bits;j+=2){ln2+=2*v/j;v/=9;}
 Pencil pen(n,d);V w=weights(K),w0=weights(K-16);
 cout<<"# N "<<n<<" modes "<<d<<" bits "<<mpf_get_default_prec()<<" K "<<K<<" workers "<<p<<"\n";
 cout<<"# t Phi_l ... intPhi_l ... Phi2_Kminus16 intPhi2_Kminus16\n"<<setprecision(26);
 for(int arg=6;arg<argc;arg++){
  R t(argv[arg]);
  if(t<=0){cerr<<"nonpositive time\n";return 2;}
  R h=ln2/t;vector<V> samples(K+1);
  atomic<int> idx{1};
  auto work=[&](){for(int j;(j=idx++)<=K;)samples[j]=pen.transfer(j*h);};
  vector<thread> threads; for(int j=1;j<p;j++)threads.emplace_back(work);work();for(auto& th:threads)th.join();
  V f(2*d),g(2*d);
  for(int j=1;j<=K;j++)for(int i=0;i<2*d;i++){
   f[i]+=w[j]*samples[j][i];if(j<=K-16)g[i]+=w0[j]*samples[j][i];
  }
  cout<<t;for(auto& x:f)cout<<" "<<h*x;cout<<" "<<h*g[0]<<" "<<h*g[d]<<endl;
 }
 return 0;
}
