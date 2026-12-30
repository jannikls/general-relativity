// Independent finite-grid certificate. See SLAB.md.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <array>
#include <cassert>
#include <numeric>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <algorithm>
#include <fstream>
#include <sstream>
using namespace std;
long prec;
struct B {
 arb_t a;
 B(long n=0){arb_init(a);arb_set_si(a,n);}
 B(const B& o){arb_init(a);arb_set(a,o.a);}
 B& operator=(const B& o){arb_set(a,o.a);return *this;}
 ~B(){arb_clear(a);}
 B widen(const B& e)const{B r(*this);arb_add_error(r.a,e.a);return r;}
 string digits(int n=14)const{
   assert(arb_is_finite(a));
   char *s=arb_get_str(a,n,ARB_STR_NO_RADIUS);
   string v(s);flint_free(s);return v;
 }
};
#define OP(sym,fun) B operator sym(const B& x,const B& y){B z;fun(z.a,x.a,y.a,prec);return z;}
OP(+,arb_add) OP(-,arb_sub) OP(*,arb_mul) OP(/,arb_div)
bool operator<(const B& x,const B& y){return arb_lt(x.a,y.a);}
bool operator>(const B& x,const B& y){return y<x;}
B powb(const B& x,int k){B z;arb_pow_ui(z.a,x.a,k,prec);return z;}
B logb(const B& x){B z;arb_log(z.a,x.a,prec);return z;}
B expb(const B& x){B z;arb_exp(z.a,x.a,prec);return z;}
B root(const B& x,int n=2){B z;arb_root_ui(z.a,x.a,n,prec);return z;}
B decimal(string s){B z;assert(!arb_set_str(z.a,s.c_str(),prec));return z;}
B frac(long n,long d){return B(n)/d;}
B bigger(B x,B y){B z;arb_max(z.a,x.a,y.a,prec);return z;}
B smaller(B x,B y){B z;arb_min(z.a,x.a,y.a,prec);return z;}
// Scaled I_{n+1}(b) series with the leading b/2 removed.
B raw(int n,B b){
 B t=1;
 for(int i=1;i<=n;i++)t=t*b/(2*i+2);
 B s=t;
 assert(b>0&&b<17);
 for(int i=1;i<=96;i++){t=t*b*b/(4*i*(n+i+1));s=s+t;}
 return s.widen(t/100);
}
B u1(B b){return raw(1,b)/raw(0,b);}
void init(int argc,char** argv){
 assert(argc==2);prec=stoi(argv[1]);assert(prec==256||prec==512);
 flint_set_num_threads(1);
}
using Pt=array<int,2>;
using State=array<int,3>;
struct Matrix {
 arb_mat_t mat;
 int n;
 Matrix(int r,int c):n(r){arb_mat_init(mat,r,c);}
 Matrix(const Matrix& a):n(a.n){arb_mat_init(mat,n,arb_mat_ncols(a.mat));arb_mat_set(mat,a.mat);}
 ~Matrix(){arb_mat_clear(mat);}
 B get(int i,int j=0)const{B x;arb_set(x.a,arb_mat_entry(mat,i,j));return x;}
 void put(int i,int j,B x){arb_set(arb_mat_entry(mat,i,j),x.a);}
};
// Triangle expression in square roots, character multiplication on one leg.
using Leg=map<Pt,B>;
Leg spatial(int p,int q,int s,int cut,const vector<B>& u){
 Leg last,cur={{{p,s},1}},ans;
 for(int j=0;j<=2*cut;j++){
   Leg next;
   for(auto [r,b]:cur){
     auto [i,l]=r;
     if(i<=cut)ans[r]=ans[r]+b*(j+1)*u[j];
     if(j==2*cut)continue;
     for(int x:{i+1,i-1})for(int y:{l+1,l-1}){
       if(x<0||y<abs(x-q)||y>x+q||x>3*cut-j-1)continue;
       int m=min(x,i),n=min(y,l);
       auto sq=[](int a){return a*a;};
       int a=(x-i==y-l)?sq(m+n+3)-sq(q+1):sq(q+1)-sq(m-n);
       next[{x,y}]=next[{x,y}]+b*a/(4*root((x+1)*(i+1)*(y+1)*(l+1)));
     }
   }
   for(auto [r,v]:last)if(r[0]<=3*cut-j-1)next[r]=next[r]-v;
   last.swap(cur);cur.swap(next);
 }
 return ans;
}
B endpoint(int width,B b){
 B z=raw(0,b),tol=decimal("1e-8");
 vector<B> u;
 for(int i=0;i<=30;i++)u.push_back(raw(i,b)/z);
 assert(powb(u[15],3)<tol);
 int cut=0;
 vector<State> keys;vector<B> scale;
 for(int p=0;p<15;p++)for(int q=0;q<(width==1?1:15);q++)
   for(int s=p+q;s>=abs(p-q);s-=2){
     B c=powb(u[p]*u[q],3)*u[s];
     if(c<tol)continue;
     keys.push_back({p,q,s});scale.push_back(root(c));cut=max({cut,p,q});
   }
 int N=keys.size();
 Matrix G(N,N),v(N,1),y(N,1);
 map<State,Leg> legs;
 for(auto [p,q,s]:keys){
   legs[{p,q,s}]=spatial(p,q,s,cut,u);
   if(width==2)legs[{q,p,s}]=spatial(q,p,s,cut,u);
 }
 for(int i=0;i<N;i++)for(int j=0;j<=i;j++){
   auto [p,q,s]=keys[i];auto [r,h,t]=keys[j];B x;
   if(width==1)x=legs[keys[i]][{r,t}];
   else for(int l=abs(r-q);l<=r+q;l+=2)
      x=x+legs[keys[i]][{r,l}]*legs[{h,r,t}][{q,l}];
   x=x*scale[i]*scale[j];G.put(i,j,x);G.put(j,i,x);
 }
 assert(arb_contains_si(arb_mat_entry(G.mat,0,0),1));
 // Compress orthogonally to an arbitrary unit trial vector. No gap assumption.
 v.put(0,0,1);
 for(int j=0;j<=12;j++){
   arb_mat_mul(y.mat,G.mat,v.mat,prec);
   if(j==12)break;
   B norm;for(int i=0;i<N;i++)norm=norm+powb(y.get(i),2);
   for(int i=0;i<N;i++)v.put(i,0,y.get(i)/root(norm));
 }
 B dot;for(int i=0;i<N;i++)dot=dot+v.get(i)*y.get(i);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)
   G.put(i,j,G.get(i,j)-v.get(i)*y.get(j)-v.get(j)*y.get(i)+dot*v.get(i)*v.get(j));
 for(int j=0;j<6;j++)arb_mat_mul(G.mat,G.mat,G.mat,prec);
 B tr;for(int i=0;i<N;i++)tr=tr+G.get(i,i);
 // Tiny meshes with no retained excitation have exactly zero compression.
 B error=tol*powb(expb(b)/z,width);
 if(N==1)return error;
 assert(tr>0);
 return root(tr,64)+error;
}
void mesh(){
 for(int w:{1,2})for(int k=1;k<=4;k++){
   B worst;int cells=k==1?100:10;
   for(int i=1;i<=cells;i++){
     B b=k-1+frac(i,cells);
     B x=endpoint(w,b);
     worst=bigger(worst,x*expb(frac(2*w,cells)));
   }
   B loss=powb(worst,2*k);
   cout<<"mesh faces "<<w<<" k "<<k<<" cells "<<cells<<" rho <= "<<worst.digits()<<" loss <= "<<loss.digits()<<endl;
   assert(loss<decimal(".00001"));
 }
}
int main(int argc,char**argv){init(argc,argv);mesh();cout<<"mesh OK"<<endl;}
