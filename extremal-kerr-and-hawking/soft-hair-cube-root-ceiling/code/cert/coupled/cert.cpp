#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/acb_mat.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <thread>
#include <atomic>
#include <algorithm>
#include <cmath>
using namespace std;
int prec;
void check(bool b,const char* s){if(!b){cerr<<"REJECT "<<s<<endl;exit(1);}}
struct R{
 arb_t x;
 R(long n=0){arb_init(x);arb_set_si(x,n);}
 explicit R(string s){arb_init(x);check(!arb_set_str(x,s.c_str(),prec),"decimal");}
 R(const R& b){arb_init(x);arb_set(x,b.x);}
 R& operator=(const R& b){arb_set(x,b.x);return *this;}
 ~R(){arb_clear(x);}
};
#define BIN(op,f) R operator op(const R&a,const R&b){R c;f(c.x,a.x,b.x,prec);return c;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#define UN(f,g) R f(const R&a){R c;g(c.x,a.x,prec);return c;}
UN(sq,arb_sqrt) UN(ln,arb_log) UN(ex,arb_exp) UN(lp,arb_log1p)
R pi(){R a;arb_const_pi(a.x,prec);return a;}
R cb(R a){R b;arb_root_ui(b.x,a.x,3,prec);return b;}
R pw(R a,int n){R b;arb_pow_ui(b.x,a.x,abs(n),prec);return n<0?1/b:b;}
bool operator<(const R&a,const R&b){return arb_lt(a.x,b.x);}
void show(string name,R a){cout<<name<<" ";arb_printn(a.x,32,0);cout<<endl;}
int quad(int i,int j,int tri){return i*i+j*j+tri*i*j;}
arb_mat_t Inv;vector<pair<int,int>> sites;
R gain(int tri,int pat){
 int r=7;
 vector<pair<int,int>> points{{0,0}};
 for(int i=-2*r;i<=2*r;i++)for(int j=-2*r;j<=2*r;j++){
   if(quad(i,j,tri)>=r*r || (!i&&!j))continue;
   int c=(i-j+pat+120)%(tri+2);
   if(c<pat || (c==pat && (j>0 || (!j && i>0))))points.emplace_back(i,j);
 }
 int n=points.size();arb_mat_t A,L;arb_mat_init(A,n,n);arb_mat_init(L,n,n);
 for(int u=0;u<n;u++)for(int v=0;v<=u;v++){
    auto [i,j]=points[u];auto [k,l]=points[v];
    R a=quad(i-k,j-l,tri);
    R b=R(r*r-quad(i,j,tri))*(r*r-quad(k,l,tri))/(r*r);
    R g=(u==v?b:b-a*lp(b/a))/(16*pi());
    arb_set(arb_mat_entry(A,u,v),g.x);arb_set(arb_mat_entry(A,v,u),g.x);
 }
 check(arb_mat_cho(L,A,prec),"disk SPD");
 arb_mat_inv_cho_precomp(A,L,prec);
 R a;arb_set(a.x,arb_mat_entry(A,0,0));
 if(!tri){arb_mat_init(Inv,n,n);arb_mat_set(Inv,A);sites=points;}
 arb_mat_clear(A);arb_mat_clear(L);
 R d=1/sq(a);show("gain_"+to_string(tri)+"_"+to_string(pat)+"_n"+to_string(n),d);
 return d;
}
struct Row{int j,k;vector<R> z,w;R m,H;};
void eig(Row& r){
 int n=r.w.size();
 R sum;for(auto a:r.w)sum=sum+a;
 for(auto& a:r.w)a=a/sum;
 acb_mat_t G,B;acb_mat_init(G,n,n);acb_mat_init(B,n,n);
 acb_ptr e=_acb_vec_init(n),ev=_acb_vec_init(n);
 for(int i=0;i<n;++i){
   r.m=r.m+r.w[i]*r.z[i];
   for(int j=0;j<n;++j){
     R v=r.z[i]-r.z[j];
     R z=sq(r.w[i]*r.w[j])*ex((0-v*v)/2);
     acb_set_arb(acb_mat_entry(G,i,j),z.x);
   }
 }
 check(acb_mat_approx_eig_qr(e,nullptr,B,G,nullptr,0,prec),"QR");
 check(acb_mat_eig_simple(ev,nullptr,nullptr,G,e,B,prec),"eigensystem");
 R trace;
 for(int i=0;i<n;i++){
   R a;arb_set(a.x,acb_realref(ev+i));check(0<a && arb_contains_zero(acb_imagref(ev+i)),"spectrum");
   trace=trace+a;r.H=r.H-a*ln(a);
 }
 check(arb_contains_si(trace.x,1),"trace");
 acb_mat_clear(G);acb_mat_clear(B);_acb_vec_clear(e,n);_acb_vec_clear(ev,n);
}
#include "bonus.inc"
R lower(int nt){
 const int tri=0;string tag="square"; ifstream in("new.txt");
 vector<Row> v; int j,k,n;
 int last=-100,which=0;
 while(in>>j>>k>>n){
    check(n>=2&&n<=64&&j>=-18&&j<=10&&k==which&&j==(last==-100?j:last+(!which)),"layers");
    which=(which+1)%(tri+1);last=j;
    Row r;r.j=j;r.k=k;
    for(int i=0;i<n;i++){
      string z,w;check(bool(in>>z>>w),"input");r.z.emplace_back(z);r.w.emplace_back(w);
      check((i? r.z[i-1]<r.z[i]:arb_is_zero(r.z[i].x))&&0<r.w[i],"alphabet");
    }
    v.push_back(r);
 }
 check(in.eof()&&which==0&&!v.empty(),"data EOF");
 vector<R> ds;for(int a=tri+1;a>0;a--)ds.push_back(gain(tri,a));
 atomic<int> id{0};vector<thread> pool;
 for(int t=0;t<nt;t++)pool.emplace_back([&]{
   for(int i;(i=id++)<(int)v.size();)eig(v[i]);
   flint_cleanup();
 });
 for(auto &t:pool)t.join();
 R S,M;
 for(auto&r:v){
   R h=sq(pw(tri+2,-r.j));
   R w=(tri?2/sq(3):R(1))/(tri+2)/(h*h);
   S=S+w*r.H;M=M+w*r.m/(ds[r.k]*h);
   check(h<800 && r.z.back()<100,"edge spacing and peak");
 }
 if(!tri){show("first_S",S);S=S+bonus(v,ds[0],nt);}
 check(R("5.15360170")<S&&M<R("24.53641830"),"Lean inputs");
 R witness=S*cb(16/(M*M));
 cout<<tag<<"_rows "<<v.size()<<endl;
 show(tag+"_S",S);show(tag+"_M",M);show(tag+"_C",witness);
 check(1<M&&M<50,"mass range");
 check(R("1.5379541")<witness,"witness comparison");
 return witness;
}
R realG(R v){
 R n=2*v/(sq(1+4*v)+1);
 return lp(n)+n*lp(1/n);
}
#include "upper.inc"
int main(int argc,char**argv){
 check(argc>=3,"arguments");prec=stoi(argv[1]);int nt=stoi(argv[2]);
 check((prec==256||prec==512)&&nt>=1&&nt<=18,"precision/threads");
 cout<<"bits "<<prec<<" threads "<<nt<<endl;
 R U=upper(nt);
 R lo("1.53795"),hi("4.65461"),b=R("1.02")/sq(R("0.98"))*R("1e45"),f=cb(b*b/16);
 R exponent=1/pw(hi,3);
 show("ratio",hi/lo);show("cpurify",exponent);
 show("factor_Poisson",pw(R("5.52106")/hi,3));show("factor_Baseline",pw(R("110.329517")/hi,3));
 show("budget",b);show("F_lower_endpoint",lo*f);show("F_upper_endpoint",hi*f);
 check(U<R("4.654609")&&U<hi&&hi/lo<R("3.02651"),"dual/ratio");
 check(R("0.00991631")<exponent && R(13317)<pw(R("110.329517")/hi,3),"clock");
 check(R("6.22625e29")<lo*f&&hi*f<R("1.88438e30"),"finite bracket");
 R q("1e250"),delta("1e-120"),p("1e-120");
 R small=120*ex(R("1.8")*ln(R("1e-63"))+ln(q)/5);
 R tail=15*ex(R("1.8")*ln(R("1e186"))-R("1.6")*ln(q));
 R gridGap=2*p*(1-ln(p))+R("2.2")*cb(pw(delta*b,2))+small+tail+R("1e-100");
 show("grid_gap_bound",gridGap);
 check(gridGap<R("1e-48"),"grid comparison");
 check(R("1e-17")<R("0.04")/cb(b)-R("2.2")/cb(R("1e65")),"tail slope");
 R eps("1.5e-7"),k(".00015"),s=k*k/50;
 R overlap=1-(2-sq(2))*eps;
 R A=cb(b/((1+eps)*overlap*overlap)),H=A*k*eps;
 check(R("1e15")<A && 1+120/pw(H,2)+1000/pw(H,4)<pw(1+eps,2),"localization");
 R low=cb(16)*(s*(3-ln(s))+k*k/(4*pi())*(3+ln(16/s/pw(k,4))/2));
 R high=cb(pw((1+eps)*overlap*overlap,2))/pw(1-eps,2);
 R finiteRatio=high*(1+R("1e-48")/(f*lo))+low/lo;
 show("tile_side",A);show("low",low);show("high_factor",high);show("reduction_factor",finiteRatio);
 check(low<R("1.756e-7")&&high<R("1.000000283")&&finiteRatio<R("1.00000040"),"finite transfer");
 R w=lower(nt);
 check(lo<w*(1-R("1e-7")),"finite witness margin");
 cout<<"END"<<endl;
}
