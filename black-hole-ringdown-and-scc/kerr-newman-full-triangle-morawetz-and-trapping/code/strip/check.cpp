// C++17 + FLINT 3. One scratch directory per host. No OpenMP.
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdlib>
// Input and root-sign checks are required in optimized builds too.
#define REQUIRE(expr) do { if (!(expr)) { std::cerr << "check failed: " #expr << std::endl; std::exit(2); } } while (false)
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <thread>
#include <vector>
using namespace std;
long prec;
struct Ball{
 arb_t a;
 Ball(long d=0){arb_init(a);arb_set_si(a,d);}
 Ball(const Ball& b){arb_init(a);arb_set(a,b.a);}
 ~Ball(){arb_clear(a);}
 Ball& operator=(const Ball& b){arb_set(a,b.a);return *this;}
 bool pos()const{return arb_is_positive(a);}
 bool neg()const{return arb_is_negative(a);}
 bool nn()const{return arb_is_nonnegative(a);}
 Ball lo()const{Ball v;arb_get_lbound_arf(arb_midref(v.a),a,prec);return v;}
 Ball hi()const{Ball v;arb_get_ubound_arf(arb_midref(v.a),a,prec);return v;}
 double dbl()const{return arf_get_d(arb_midref(a),ARF_RND_NEAR);}
};
#define BIN(OP,F) Ball operator OP(const Ball& x,const Ball& y){Ball v;F(v.a,x.a,y.a,prec);return v;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
Ball sym(const Ball& x){Ball v;arb_add_error(v.a,x.a);return v;}
Ball root(const Ball& x){Ball v;arb_sqrt(v.a,x.a,prec);return v;}
Ball hull(const Ball& x,const Ball& y){Ball v;arb_union(v.a,x.a,y.a,prec);return v;}
// c + g*s + h*t + r, (s,t) in [-1,1]^2. All four entries are balls.
struct Model{
 Ball c,g,h,r;
 Model(long z=0):c(z){}
 Model(Ball C,Ball G=0,Ball H=0,Ball R=0):c(C),g(G),h(H),r(R){}
 Ball dev()const{return sym(g)+sym(h)+r;}
 Ball range()const{return c+dev();}
 Model inv()const{
   Ball i=Ball(1)/c,d=dev(),ii=i*i;
   return {i,0-g*ii,0-h*ii,ii*(d*d/range()-r)};
 }
 Model sqrtm()const{
   Ball t=root(c),d=dev(),w=t+root(range());
   return {t,g/(2*t),h/(2*t),(r-d*d/(w*w))/(2*t)};
 }
 void addmul(const Model& v,long n){
   arb_addmul_si(c.a,v.c.a,n,prec);arb_addmul_si(g.a,v.g.a,n,prec);
   arb_addmul_si(h.a,v.h.a,n,prec);arb_addmul_si(r.a,v.r.a,n,prec);
 }
};
Model operator+(const Model& a,const Model& b){return {a.c+b.c,a.g+b.g,a.h+b.h,a.r+b.r};}
Model operator-(const Model& a,const Model& b){return {a.c-b.c,a.g-b.g,a.h-b.h,a.r-b.r};}
Model operator*(const Model& a,const Model& b){
 return {a.c*b.c,a.g*b.c+a.c*b.g,a.h*b.c+a.c*b.h,a.r*b.c+a.c*b.r+a.dev()*b.dev()};
}
struct Term{int j,id;long c;};
struct Poly{int n=0;vector<Term> t;int ek[40];long bin[40];};
using Key=array<int,6>;
map<Key,int> ids;
vector<array<int,2>> factors;
vector<Poly> polys;
int make(Key k){
 if(ids.count(k))return ids.at(k);
 int i=0;while(i<6&&!k[i])i++;
 REQUIRE(i<6);Key m=k;m[i]--;Key unit={};unit[i]=1;
 int a=ids.at(unit),b=make(m),id=factors.size();
 factors.push_back({a,b});ids[k]=id;return id;
}
void read_data(const string& path){
 ifstream in(path);int np=0;in>>np;REQUIRE(np==2||np==4);
 for(int i=-1;i<6;i++){Key k={};if(i>=0)k[i]=1;ids[k]=i+1;factors.push_back({-1,-1});}
 for(int z=0;z<np;z++){
   Poly p{};fill(p.ek,p.ek+40,100);
   int n=0;in>>n;REQUIRE(in && n>0);vector<Key> keys(n);p.t.resize(n);
   for(int i=0;i<n;i++){
     auto &t=p.t[i];in>>t.j;REQUIRE(t.j>=0&&t.j<40);
     for(auto& d:keys[i]){in>>d;REQUIRE(d>=0&&d<20);}in>>t.c;REQUIRE(in);
     p.n=max(p.n,t.j);p.ek[t.j]=min(p.ek[t.j],keys[i][0]);
   }
   for(int i=0;i<n;i++){
     auto &t=p.t[i];keys[i][0]-=p.ek[t.j]; t.id=make(keys[i]);
   }
   p.bin[0]=1;for(int j=1;j<=p.n;j++)p.bin[j]=p.bin[j-1]*(p.n-j+1)/j;
   for(int j=0;j<=p.n;j++)if(p.ek[j]==100)p.ek[j]=0;
   polys.push_back(std::move(p));
 }
 string extra;REQUIRE(!(in>>extra));
}
using Row=vector<Ball>;
using Rows=vector<Row>;
bool good(const Row& a,bool infinity){
 if(!a.front().pos()||(!infinity&&!a.back().pos()))return false;
 for(auto& b:a)if(!b.nn())return false;
 return true;
}
bool cover(const Rows& a,int dep,bool last,long& steps){
 ++steps;
 if(good(a[0],last)&&good(a[1],last)&&(a.size()==2||good(a[2],last)||good(a[3],last)))return true;
 if(dep>=10)return false;
 Rows L=a,R=a;
 for(int k=0;k<(int)a.size();k++){
  Row v=a[k];int n=v.size()-1;
  for(int j=1;j<=n;j++){
    for(int i=0;i<=n-j;i++){
      arb_add(v[i].a,v[i].a,v[i+1].a,prec);arb_mul_2exp_si(v[i].a,v[i].a,-1);
    }
    L[k][j]=v[0];R[k][n-j]=v[n-j];
  }
 }
 return cover(L,dep+1,false,steps)&&cover(R,dep+1,last,steps);
}
struct Box{Ball a,b,c,d;};
// root of 2 K X^3 + L X^2 - 8. Use a floating-point seed only;
// each bound is verified by an Arb sign test at a dyadic number.
Ball bound(Ball K,Ball L,int s){
 double a=0,b=3;
 for(int i=0;i<48;i++){double m=(a+b)/2;if((2*K.dbl()*m+L.dbl())*m*m<8)a=m;else b=m;}
 Ball X;arb_set_d(X.a,(a+b)/2+s*1e-10);
 REQUIRE(X.pos()&&(s*((2*K*X+L)*X*X-8)).pos());return X;
}
struct Stats{long tests=0,out=0,leaves=0,steps=0,failed=0,depth=0;string record;};
int test(const Box& box,Stats& st,bool legacy){
 auto [a,b,c,d]=box;
 Model P((a+b)/2,(b-a)/2),R((c+d)/2,0,(d-c)/2);
 Model D,K,X,L,B;
 if(legacy){
   X=P;K=R;Model I=X.inv();
   D=4*I*I-1-K*(X+1);
   if((D.range()-1).pos()||(D.range()-Ball(3)/20).neg()||(D-K).range().neg())return -1;
   if(!D.range().pos())return 0;
   L=2+2*D+2*K;
   B=8+4*D+4*(1-D)*(D-K)*D.inv()*D.inv();
 }else{
   D=P;K=D*(1-R);L=2+2*D+2*K;
   Model eta=polys.size()==2?Model(1):Model(Ball(1)/10);
   B=8+4*D+4*eta*(1-D)*R*D.inv();
   Ball loK=a*(1-d),hiK=b*(1-c);
   Ball xl=bound(hiK,2+2*b+2*hiK,-1),xh=bound(loK,2+2*a+2*loK,1);
   // Affine implicit root approximation, with residual divided by the exact secant slope.
   Ball xc=(xl+xh)/2;
   Ball m=6*K.c*xc*xc+2*L.c*xc;
   Model Z(xc,0-(2*K.g*xc+L.g)*xc*xc/m,0-(2*K.h*xc+L.h)*xc*xc/m);
   Ball H=hull(xl,xh),z=Z.range();
   Ball slope=2*K.range()*(H*H+H*z+z*z)+L.range()*(H+z);
   if(!slope.pos())return 0;
   X=Z;X.r=0-((2*K*Z+L)*Z*Z-8).range()/slope;
 }
 Model U=(Model(25)-16*D).sqrtm()*Model(Ball(1)/2);
 if(!arb_is_finite(U.c.a)||!arb_is_finite(U.r.a))return 0;
 vector<Model> V={1,K,X,D,L,B,U};V.reserve(factors.size());
 for(int i=7;i<(int)factors.size();i++)V.push_back(V[factors[i][0]]*V[factors[i][1]]);
 Rows rows;
 for(auto& p:polys){
   vector<Model> m(p.n+1);
   for(auto& t:p.t)m[t.j].addmul(V[t.id],t.c);
   Row r;
   for(int j=0;j<=p.n;j++){
     Ball v=m[j].range().lo();
     if(p.ek[j]){
       Ball lo=K.range().lo(),hi=K.range().hi();if(lo.neg())lo=0;
       Ball w=v;
       Model z=m[j];
       for(int l=0;l<p.ek[j];l++){w=w*(v.nn()?lo:hi);z=z*K;}
       v=z.range().lo();if((w.lo()-v).pos())v=w.lo();
     }
     r.push_back(v/p.bin[j]);
   }
   rows.push_back(std::move(r));
 }
 return cover(rows,0,true,st.steps);
}
void work(Box z,int depth,Stats& st,bool legacy){
 ++st.tests;st.depth=max(st.depth,(long)depth);
 int n=test(z,st,legacy);
 if(n<0){++st.out;st.record+='o';return;}
 if(n>0){++st.leaves;st.record+='+';return;}
 if(depth>=22||st.failed){++st.failed;st.record+='!';return;}
 auto [a,b,c,d]=z;
 if(legacy?(b-a).dbl()>=(d-c).dbl():(b-a).dbl()/a.dbl()>=(d-c).dbl()/(0.1+c.dbl())){
   Ball t=(a+b)/2;st.record+='X';work({a,t,c,d},depth+1,st,legacy);work({t,b,c,d},depth+1,st,legacy);
 }else{
   Ball t=(c+d)/2;st.record+='Y';work({a,b,c,t},depth+1,st,legacy);work({a,b,t,d},depth+1,st,legacy);
 }
}
Ball parseRatio(string s){auto i=s.find('/');return i==string::npos?Ball(stol(s)):Ball(stol(s.substr(0,i)))/stol(s.substr(i+1));}
int main(int argc,char** argv){
 REQUIRE(argc==6);prec=stol(argv[1]);int nt=stoi(argv[2]);
 REQUIRE(prec>0 && nt>0);read_data(argv[3]);
 flint_set_num_threads(1);
 string mode=argv[4];bool legacy=mode=="legacy";vector<Box> jobs;
 if(legacy){
   ifstream f("legacy.txt");string a,b,c,d;while(f>>a){REQUIRE(f>>b>>c>>d);jobs.push_back({parseRatio(a),parseRatio(b),parseRatio(c),parseRatio(d)});}
   REQUIRE(f.eof()&&polys.size()==2&&jobs.size()==5222);
 }else{
   int l=stoi(mode),u=stoi(argv[5]);REQUIRE(l>0&&u<=100&&u>l);
   for(int i=l;i<u;i++)for(int j=0;j<8;j++)jobs.push_back({Ball(i)/100,Ball(i+1)/100,Ball(j)/8,Ball(j+1)/8});
 }
 cout<<"FLINT "<<flint_version<<" arb_bits="<<prec<<" workers="<<nt<<" polys="<<argv[3]<<" mode="<<mode<<" "<<argv[5]<<" jobs="<<jobs.size()<<" model_count="<<factors.size()<<endl;
 auto start=chrono::steady_clock::now();vector<Stats> results(jobs.size());atomic<int> next(0);
 vector<thread> pool;
 for(int t=0;t<nt;t++)pool.emplace_back([&]{
   for(;;){int j=next++;if(j>=(int)jobs.size())break;
     work(jobs[j],0,results[j],legacy);
     if(results[j].failed)cerr<<"unresolved job "<<j<<endl;
   }
   flint_cleanup();
 });
 for(auto& t:pool)t.join();
 Stats s;
 for(int i=0;i<(int)jobs.size();i++){
   auto& r=results[i];s.tests+=r.tests;s.out+=r.out;s.leaves+=r.leaves;s.steps+=r.steps;s.failed+=r.failed;s.depth=max(s.depth,r.depth);
   cout<<i<<" "<<r.record<<"\n";
 }
 cout<<"tests="<<s.tests<<" outside="<<s.out<<" certified="<<s.leaves<<" radial_nodes="<<s.steps<<" max_depth="<<s.depth<<" failed="<<s.failed<<" elapsed_s="<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
 REQUIRE(s.tests==2*(s.out+s.leaves+s.failed)-(long)jobs.size());
 return s.failed?1:0;
}
