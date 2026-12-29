// Total-degree Taylor models on a complex unit polydisk.
#include <flint/acb.h>
#include <flint/flint.h>
#include <array>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
using namespace std;
using Index=array<int,4>;
struct Link{int i,j,k;};
static int prec=112,D,K;
static vector<int> deg;
static vector<Link> links;
struct Model{
 acb_ptr a;
 mag_t e;
 Model():a(_acb_vec_init(K)){mag_init(e);}
 ~Model(){_acb_vec_clear(a,K);mag_clear(e);}
 void norms(mag_ptr s){
  mag_t v;mag_init(v);
  for(int i=0;i<K;i++){
    acb_get_mag(v,a+i);mag_add(s+deg[i],s+deg[i],v);
  }
  mag_clear(v);
 }
};
extern "C"{
const char* version(){return flint_version;}
void setup(int d){
 if(K!=0 || d!=4)abort(); // fixed proof layout, no live reconfiguration
 D=d;deg.clear();links.clear();map<Index,int> ids;
 for(int k=0;k<=D;k++)for(int l=k;l>=0;l--)for(int m=k-l;m>=0;m--)for(int n=k-l-m;n>=0;n--){
  ids[{l,m,n,k-l-m-n}]=deg.size();deg.push_back(k);
 }
 K=deg.size();
 for(auto [u,i]:ids)for(auto [v,j]:ids)if(deg[i]+deg[j]<=D){
   Index w;for(int a=0;a<4;a++)w[a]=u[a]+v[a];links.push_back({i,j,ids.at(w)});
 }
}
Model* make(const char* x,const char* y,int i){
 if(i<0 || i>=K)abort();
 auto z=new Model();
 if(arb_set_str(acb_realref(z->a+i),x,prec)||arb_set_str(acb_imagref(z->a+i),y,prec))abort();
 return z;
}
void release(Model* x){delete x;}
Model* plusm(Model*x,Model*y,int sub){
 auto z=new Model();
 if(sub)_acb_vec_sub(z->a,x->a,y->a,K,prec);
 else _acb_vec_add(z->a,x->a,y->a,K,prec);
 mag_add(z->e,x->e,y->e);
 return z;
}
Model* times(Model*x,Model*y,int scalar){
 auto z=new Model();
 if(scalar){
  _acb_vec_scalar_mul(z->a,x->a,K,y->a,prec);
  mag_t m;mag_init(m);acb_get_mag(m,y->a);mag_mul(z->e,x->e,m);mag_clear(m);
  return z;
 }
 for(auto [i,j,k]:links)if(!acb_is_zero(x->a+i)&&!acb_is_zero(y->a+j))acb_addmul(z->a+k,x->a+i,y->a+j,prec);
 mag_ptr r=_mag_vec_init(2*D+2),s=r+D+1;
 x->norms(r);y->norms(s);
 mag_t tail;mag_init(tail);mag_set(tail,y->e);
 for(int i=0;i<=D;i++){
   mag_addmul(z->e,r+i,tail);mag_add(tail,tail,s+D-i);
 }
 mag_addmul(z->e,x->e,tail);mag_clear(tail);_mag_vec_clear(r,2*D+2);
 return z;
}
void inflate(Model*x,const char *r){
 arb_t a;arb_init(a);mag_t m;mag_init(m);
 if(arb_set_str(a,r,prec))abort();
 arb_get_mag(m,a);mag_add(x->e,x->e,m);mag_clear(m);arb_clear(a);
}
const char* value(Model*x,int i,int imag){
 if(i>=K || i < -D-2)abort();
 static thread_local string ans;
 arb_t v;arb_init(v);
 if(i>=0)arb_set(v,imag?acb_imagref(x->a+i):acb_realref(x->a+i));
 else{
  mag_t m,acc;mag_init(m);mag_init(acc);mag_set(acc,x->e);
  for(int j=0;j<K;j++)if(deg[j]>=-i-1){
    acb_get_mag(m,x->a+j);mag_add(acc,acc,m);
  }
  arf_set_mag(arb_midref(v),acc);mag_clear(m);mag_clear(acc);
 }
 char* c=arb_get_str(v,38,0);ans=c;flint_free(c);arb_clear(v);
 return ans.c_str();
}
}
