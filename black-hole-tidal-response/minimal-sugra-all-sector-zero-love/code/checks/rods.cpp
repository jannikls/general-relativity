// Independent Arb computation. Integrate over y FIRST, using boundary terms at y=1.
// Coordinates are x,y,S (not t). The trial space is specified in PROOF.md.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/flint.h>
#include <map>
#include <tuple>
#include <thread>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <string>
using namespace std;
static long bits;
void insist(bool ok,const char* s){if(!ok){cerr<<"failure "<<s<<endl;exit(1);}}
struct Ball{
 arb_t v;
 Ball(long x=0){arb_init(v);arb_set_si(v,x);}
 Ball(const Ball& b){arb_init(v);arb_set(v,b.v);}
 Ball& operator=(const Ball& b){arb_set(v,b.v);return *this;}
 ~Ball(){arb_clear(v);}
 string str()const{char* p=arb_get_str(v,40,0);string s(p);flint_free(p);return s;}
};
#define OP(symbol,func) Ball operator symbol(const Ball& a,const Ball& b){Ball c;func(c.v,a.v,b.v,bits);return c;}
OP(+,arb_add)
OP(-,arb_sub)
OP(*,arb_mul)
OP(/,arb_div)
using Key=tuple<int,int,int>;
using Poly=map<Key,Ball>;
Ball power(int n){return n==-1?Ball():Ball(-1)/(n+1);}
Ball J0(int n){
 if(n==-2){Ball pi;arb_const_pi(pi.v,bits);return pi*pi/4;}
 Ball z;
 if(n%2==0){
   int h=-(n+2)/2;
   for(int a=min(0,h);a<max(0,h);a++)z=z+Ball(h>0?-1:1)/(2*a+1);
 }else{
   int h=-(n+1)/2;
   Ball lg;arb_const_log2(lg.v,bits);z=0-lg;
   for(int a=1;a<=(h>0?h-1:-h);a++)z=z-Ball(1)/(2*a);
   if(h<=0)z=z+Ball(1)/(1-2*h);
 }
 return z*2/(n+2);
}
// Integral x^n y^(2k) S^a Y^u. For a=-1, S=x*t.
struct Integrator{
 map<tuple<int,int,int,int>,Ball> table;
 Ball at(int n,int k,int a,int u=0){
   auto key=make_tuple(n,k,a,u);
   auto p=table.find(key);if(p!=table.end())return p->second;
   insist(k>=0 && a>=-1 && u>=0,"moment index");
   Ball z;
   if(u)z=at(n,k,a,u-1)-at(n,k+1,a,u-1);
   else if(a>0)z=at(n+2,k,a-2)+at(n,k+1,a-2)-at(n,k,a-2);
   else if(!a)z=power(n)*2/(2*k+1);
   else if(k)z=(2*power(n+1)-(2*k-1)*(at(n+2,k-1,-1,0)-at(n,k-1,-1,0)))/(2*k);
   else z=J0(n-1);
   return table.emplace(key,z).first->second;
 }
 Ball pair(const Poly& f,const Poly& g,int u,int ta=0){
   Ball ans;
   for(const auto& [a,b]:f)for(const auto& [c,d]:g){
     auto [n,j,h]=a;auto [i,k,w]=c;
     if((j+k)%2==0)ans=ans+b*d*at(n+i-ta,(j+k)/2,h+w+ta,u);
   }
   return ans;
 }
};
void inc(Poly& f,Key k,Ball v){
 if(arb_is_zero(v.v))return;
 f[k]=f[k]+v;
 if(arb_is_zero(f[k].v))f.erase(k);
}
// L on Y^(m/2) x^i y^j S^a, with Y^(m/2-1) stripped off.
// Use L0 S=2(x^2-y^2)/S and the two terms in grad S . grad(x^i y^j Y^(m/2)).
Poly applyL(Key k,int m){
 auto [i,j,a]=k;Poly f;
 auto flux=[&](int n,int l,int b,int c){
   inc(f,{n,l,b},c);inc(f,{n,l+2,b},-c);
 };
 flux(i,j,a,(i-j-m)*(i+j+m+1));
 flux(i-2,j,a,i*(1-i));
 flux(i,j-2,a,j*(j-1));
 if(a){
    flux(i+2,j,-1,2*(i+1));
    flux(i,j,-1,2*(j-i));
    flux(i,j+2,-1,-2*(j+m+1));
 }
 inc(f,k,Ball(m*m)/2);inc(f,{i+1,j,a-1},Ball(-m*m)/2);
 return f;
}
void accumulatePoly(Poly& f,const Poly& g,Ball q){for(auto& [k,c]:g)inc(f,k,c*q);}
void compute(int l,int m,int N){
 Integrator I;
 // Round the trial to 80 significant binary digits for cross-precision gap comparisons.
 // Integer normalisation of H in the (3,1) calculation, restored below.
 int scale=(l-m==2)?5:1;
 Poly a{{{0,l-m,0},scale}};
 if(scale==5)inc(a,{0,0,0},-1);
 Ball D=(2*l+1)*I.pair(a,a,m)*(-1); // FP integral of x^0 = -1
 Poly P,R;
 for(const auto& [k,v]:a){
   int j=get<1>(k);
   inc(P,{l,j,0},v);
   if(l>1)inc(P,{l-2,j,0},v*Ball(-4*l*(l-1)-m*m)/(16*l-8));
 }
 for(const auto& [k,v]:P)accumulatePoly(R,applyL(k,m),v);
 Ball fp=I.pair(P,R,m-1);
 vector<Poly> basis,deriv;
 for(int sheet=1;sheet>=0;--sheet)for(int j=0;j<N;j++)for(int i=1;i<=2*N;i++){
   Key k={-i-(1-l%2)-sheet,2*j+(l-m)%2,sheet};
   basis.push_back({{k,1}});deriv.push_back(applyL(k,m));
 }
 int d=int(basis.size());
 arb_mat_t G,B,C;arb_mat_init(G,d,d);arb_mat_init(B,d,1);arb_mat_init(C,d,1);
 for(int i=0;i<d;i++){
   arb_set(arb_mat_entry(B,i,0),I.pair(basis[i],R,m-1).v);
   for(int j=0;j<d;j++)arb_neg(arb_mat_entry(G,i,j),I.pair(basis[i],deriv[j],m-1).v);
 }
 for(int i=0;i<d;i++)for(int j=0;j<i;j++)
    insist(arb_overlaps(arb_mat_entry(G,i,j),arb_mat_entry(G,j,i)),"energy symmetry");
 insist(arb_mat_solve(C,G,B,bits),"energy solve");
 Poly f,h=R;
 for(int i=0;i<d;i++){
   Ball c;arf_set_round(arb_midref(c.v),arb_midref(arb_mat_entry(C,i,0)),80,ARF_RND_NEAR);
   accumulatePoly(f,basis[i],c);accumulatePoly(h,deriv[i],c);
 }
 arb_mat_clear(G);arb_mat_clear(B);arb_mat_clear(C);
 Ball energy=I.pair(f,h,m-1)+I.pair(f,R,m-1);
 Ball gap=(2*I.pair(h,h,m-1,1)-I.pair(h,h,m-1,2))/(m*m);
 Ball lower=(fp+energy)/D,upper=(fp+energy+gap)/D, width=gap/D;
 Ball small;arb_set_str(small.v,"1e-19",bits);
 insist(arb_is_positive(D.v)&&arb_is_positive(gap.v)&&arb_is_positive(energy.v),"positivity");
 insist(arb_lt(width.v,small.v) && (l==2?arb_is_negative(upper.v):arb_is_positive(lower.v)),"width or sign");
 auto normal=[&](Ball z){return (z/(scale*scale)).str();};
 cout<<"MODE "<<l<<m<<" FP "<<normal(fp)<<" D "<<normal(D)<<" E_LO "<<normal(energy)
     <<" E_GAP "<<normal(gap)<<" K_LO "<<lower.str()<<" K_HI "<<upper.str()<<" WIDTH "<<width.str()<<endl;
}
void replay(){
 flint_set_num_threads(1);
 cout<<"FLINT "<<flint_version<<" BITS "<<bits<<" THREADS "<<flint_get_num_threads()<<endl;
 for(auto [l,m]:vector<pair<int,int>>{{1,1},{2,1},{3,1},{3,3}})compute(l,m,7);
 flint_cleanup();
}
int main(int argc,char** argv){
 insist(argc==2,"bits");bits=stol(argv[1]);insist(bits==256||bits==512,"precision");
 thread worker(replay);worker.join();flint_cleanup_master();cout<<"PASS"<<endl;
}
