#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb_mat.h>
#include <flint/flint.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <thread>
#include <stdexcept>
#include <string>
#include <algorithm>
using namespace std;
long prec;
int nt;
void check(bool b, const string& msg="failed enclosure"){if(!b)throw runtime_error(msg);}
struct R {
 arb_t a;
 R(long n=0){arb_init(a);arb_set_si(a,n);}
 R(const R& b){arb_init(a);arb_set(a,b.a);}
 R(R&& b) noexcept {arb_init(a);arb_swap(a,b.a);}
 ~R(){arb_clear(a);}
 R& operator=(R b){arb_swap(a,b.a);return *this;}
 R& operator+=(const R& b){arb_add(a,a,b.a,prec);return *this;}
 R& operator-=(const R& b){arb_sub(a,a,b.a,prec);return *this;}
};
R num(const string& s){R z;check(!arb_set_str(z.a,s.c_str(),prec)&&arb_is_finite(z.a),"decimal");return z;}
R read(ifstream& in){string s;in>>s;check(bool(in),"read");return num(s);}
ostream& operator<<(ostream& o,const R& z){char *s=arb_get_str(z.a,23,0);o<<s;flint_free(s);return o;}
#define OP(C,F) R operator C(const R& x,const R& y){R z;arb_##F(z.a,x.a,y.a,prec);return z;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
bool operator<(const R& a,const R& b){return arb_lt(a.a,b.a);}
bool operator>(const R& a,const R& b){return b<a;}
R powr(const R& x,int n){R z;arb_pow_ui(z.a,x.a,n,prec);return z;}
R sqrtR(const R& x){R z;arb_sqrt(z.a,x.a,prec);return z;}
R expR(const R& x){R z;arb_exp(z.a,x.a,prec);return z;}
R absR(const R& x){R z;arb_abs(z.a,x.a);return z;}
R sym(const R& e){R z;arb_add_error(z.a,e.a);return z;}
R cospi(const R& x){R z;arb_cos_pi(z.a,x.a,prec);return z;}
R pi(){R z;arb_const_pi(z.a,prec);return z;}
void maxi(R& x,const R& v){arb_max(x.a,x.a,v.a,prec);}
void mini(R& x,const R& v){arb_min(x.a,x.a,v.a,prec);}
using V=vector<R>;
V leg(const R& x,int n){
 V p(n+1);p[0]=1;if(n)p[1]=x;
 for(int k=2;k<=n;k++)p[k]=((2*k-1)*x*p[k-1]-(k-1)*p[k-2])/k;
 return p;
}
R node(int i,int n,int half){return cospi(R(2*i+1)/(2*n*(half?2:1)));}
R loss(int d,int n,int half){return powr(pi()*d/(2*n*(half?2:1)),2)/2;}
R gauss(int i,int n,R& w){R x;arb_hypgeom_legendre_p_ui_root(x.a,w.a,n,i,prec);return x;}
void end_input(ifstream& in){
 string extra;
 check(!(in>>extra) && in.eof() && !in.bad(),"unexpected input tail");
}
void rt(string name){
 ifstream in("inputs/"+name+".in");int l,e,n;in>>l>>e>>n;check(in&&n==48&&l>=2&&l<=3&&e>=1&&e<=3);
 check(name=="rt"+to_string(l)+to_string(e),"RT identity");
 V c(n+1);R bound;
 for(auto& v:c){v=read(in);bound+=absR(v);}
 end_input(in);
 R amp=R(e)/10, B=2*amp+2*bound;
 check(B<3,"RT exponent");
 // The exponential is evaluated directly at nodes. Its Taylor polynomial is only used in the proof.
 int degree=32*n,N=2*degree;
 R tail=expR(B)*powr(B,33);for(int i=1;i<=33;i++)tail=tail/i;
 R err;
 for(int i=0;i<N;i++){
  V p=leg(node(i,N,0),n);R q,L;
  for(int j=0;j<=n;j++){R a=p[j]*c[j];q+=a;L-=j*(j+1)*a;}
  maxi(err,absR(L-1-l*(l+1)*amp*p[l]+expR(2*amp*p[l]-q)));
 }
 R res=(err+tail)/(1-loss(degree,N,0))+tail;
 R shift=2*res*expR(B);
 check(shift>0&&shift<num("0.000001")&&expR(shift)<2,"RT barrier");
 R norm,area;
 for(int i=0;i<=degree/2;i++){
  R w,x=gauss(i,degree/2+1,w);V p=leg(x,n);R q;
  for(int j=0;j<=n;j++)q+=p[j]*c[j];
  norm+=w*expR(2*amp*p[l])/2;area+=w*expR(2*amp*p[l]+2*q)/2;
 }
 R ratio=(area+sym(2*tail))*expR(sym(2*shift))/powr(norm+sym(2*tail),3);
 check(ratio>1,"RT area");
 R lower=num(name=="rt21"?"1.00196465088952":name=="rt23"?"1.01762629505298":"1.02263537182085");
 check(lower<ratio && ratio<lower+num("1e-14"),"RT published interval");
 cout<<name<<" residual_bound="<<res<<" q_error="<<shift<<" area_ratio="<<ratio<<" RP="<<1/sqrtR(ratio)<<endl;
}
void extreme(){
 ifstream in("inputs/extreme.in");int l;in>>l;check(in&&l==32);
 V c(l+1);R rad;
 for(int k=0;k<=l;k++){c[k]=read(in);if(k)rad+=absR(c[k]);}
 end_input(in);
 R gmin=c[0]-rad,gmax=c[0]+rad;
 check(gmin>1&&gmax<2);
 int N=14*l;R err;
 for(int i=0;i<N;i++){
  R x=node(i,N,1); V p=leg(x,2*l);R g,L;
  for(int k=0;k<=l;k++){R b=c[k]*p[2*k];g+=b;L-=2*k*(2*k+1)*b;}
  maxi(err,absR(powr(g,7)*(L-g/4)+R(9)/4*(1-x*x)));
 }
 R eps=err/(1-loss(16*l,N,1))/powr(gmin,7),d=4*eps;
 check(d<num("1e-18"));
 R area,T;
 for(int k=0;k<=l;k++)T+=c[k]*c[k]*(R(1)/4+2*k*(2*k+1))/(4*k+1);
 for(int i=0;i<2*l+1;i++){
  R w,x=gauss(i,4*l+2,w);V p=leg(x,2*l);R g;
  for(int k=0;k<=l;k++)g+=p[2*k]*c[k];
  area+=w*powr(g+sym(d),4);
 }
 R S=4*(T+sym(gmax*eps))/9+sym(6*d/powr(gmin-d,7));
 R M=6*S, y=1/(area*area), C=(M*M-area/4-1/area)*powr(area,3);
 check(y<num("0.174")&&C>num("0.83894165")&&C<num("0.83894166"));
 cout<<"extreme residual_bound="<<eps<<" R2="<<area<<" y="<<y<<" M="<<M<<" spin="<<1/(M*M)<<" RP="<<M/sqrtR(area/4+1/area)<<" C="<<C<<endl;
}
struct Mat {
 arb_mat_t m;
 Mat(int n,int l){arb_mat_init(m,n,l);}
 ~Mat(){arb_mat_clear(m);}
 void put(int i,int j,const R& v){arb_set(arb_mat_entry(m,i,j),v.a);}
 R get(int i,int j)const{R v;arb_set(v.a,arb_mat_entry(m,i,j));return v;}
 void product(const Mat& x,const Mat& y){arb_mat_mul(m,x.m,y.m,prec);}
};
struct Stats{R low=100,high,err;};
R finite(string label){
 R J=num(label);
 ifstream in("inputs/j"+label+".in");string j;int N,L;in>>j>>N>>L;check(in&&label==j&&N>2&&L>=2);
 Mat coef(N,L+1);R C;
 for(int i=0;i<N;i++)for(int k=0;k<=L;k++){R v=read(in);if(!k&&!i) C=v;else coef.put(i-(!k),k,v);}
 end_input(in);
 int ns=12*(N+1),nv=12*L;
 Mat angular(L+1,nv);V q(nv);
 for(int v=0;v<nv;v++){
  R x=node(v,nv,1);V p=leg(x,2*L);
  q[v]=R(9)*J*J*(1-x*x)/16;
  for(int k=0;k<=L;k++) angular.put(k,v,p[2*k]);
 }
 vector<Stats> results(nt);vector<thread> threads;
 for(int b=0;b<nt;b++) threads.emplace_back([&,b](){
  int start=b*ns/nt,n=(b+1)*ns/nt-start;
  Mat T(n,N),H(n,N),val(n,L+1),op(n,L+1),F(n,nv),A(n,nv);
  V D(n);
  for(int i=0;i<n;i++){
   R s=node(i+start,ns,1),t=2*s*s-1,d=1-s*s;D[i]=d;
   R prev=1,cur=t,der=0,dc=4*s;
   for(int a=0;a<N;a++){
    if(N>145 && a){
     R angle=R(2*(start+i)+1)/(4*ns);
     prev=cospi(2*a*angle);
     der=2*a*cospi(R(1)/2-2*a*angle)/sqrtR(d);
    }
    T.put(i,a,prev);H.put(i,a,(8*s*s-4*d-4*a*a*d)*prev-7*d*s*der);
    R next=2*t*cur-prev,dn=8*s*cur+2*t*dc-der;
    prev=cur;cur=next;der=dc;dc=dn;
   }
  }
  val.product(T,coef);op.product(H,coef);
  for(int i=0;i<n;i++)for(int k=0;k<=L;k++)op.put(i,k,op.get(i,k)-4*(2*k)*(2*k+1)*val.get(i,k));
  F.product(val,angular);A.product(op,angular);
  Stats &r=results[b];
  for(int i=0;i<n;i++){
   R d2=D[i]*D[i],base=1+C*D[i];
   for(int v=0;v<nv;v++){
    R U=base+d2*F.get(i,v),B=powr(U,7)*(A.get(i,v)-2*C)+q[v]*d2;
    mini(r.low,U);maxi(r.high,absR(U));maxi(r.err,absR(B));
   }
  }
 });
 for(auto& t:threads)t.join();
 Stats r;for(auto& x:results){mini(r.low,x.low);maxi(r.high,x.high);maxi(r.err,x.err);}
 R a=loss(2*(N+1),ns,1),b=loss(2*L,nv,1);
 R floor=r.low-(a+b)*r.high/((1-a)*(1-b));
 check(floor>0&&64*a<1&&64*b<1);
 R eps=r.err/((1-64*a)*(1-64*b)*powr(floor,7));
 R M=1+4*C+sym(2*eps),area;
 V z(L+1);for(int k=0;k<=L;k++)for(int i=0;i<N;i++)z[k]+=(i%2?-1:1)*coef.get(i,k);
 for(int i=0;i<2*L+1;i++){
  R w,x=gauss(i,4*L+2,w);V p=leg(x,2*L);R U=1+C;
  for(int k=0;k<=L;k++)U+=p[2*k]*z[k];
  area+=4*w*powr(U+sym(eps/2),4);
 }
 R K=area/4+R(J)*J/area,c=(M*M-K)*powr(area,3)/powr(R(J),4);
 cout<<"J="<<label<<" floor="<<floor<<" residual_bound="<<eps<<" M="<<M<<" R2="<<area<<" RP="<<M/sqrtR(K)<<" C="<<c<<endl;
 check(eps<num("1e-10")&&c>num("0.83636")&&((J<100&&c<num("0.849"))||c<num("0.83894165")),"finite gap");
 if(label=="286.51970") check(M<18&&area<700);
 return c;
}
#include "wave.hpp"
#include "local.hpp"
#include "bern.hpp"
int main(int argc,char**argv){
 check(argc>=3);prec=stol(argv[1]);nt=stoi(argv[2]);check(prec>=256&&nt>=1&&nt<=12);
 cout<<"FLINT "<<flint_version<<" prec="<<prec<<" std::thread workers="<<nt<<endl;
 for(string name:{"rt21","rt23","rt33"})rt(name);
 bern();extreme();local_minimum();
 for(int i=3;i<argc;i++)finite(argv[i]);
 if(argc==3){for(string j:{"0.01","1","10","100","1000","10000","256","275","285","286","286.51","286.519","286.52","286.521","286.53","287","288","290","295","300","310","400"})finite(j);wave(1);wave(2);}
 cout<<"PASS"<<endl;
}
