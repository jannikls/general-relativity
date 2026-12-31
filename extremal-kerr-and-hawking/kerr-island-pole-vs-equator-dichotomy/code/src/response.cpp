#include "ball.hpp"
// Infinite-dimensional ODE with stipulated finite polynomial RHS. No flux tail claimed.
constexpr int K=17,N=25;
using V=array<R,K>;
struct Knot{R a;V mu;};
using Table=vector<Knot>;
R interval(const R&a,const R&b){R z;arb_union(z.z,a.z,b.z,prec);return z;}
string bounds(R a){
 R b=a*1e12;arf_t u,v;arf_init(u);arf_init(v);
 arb_get_interval_arf(u,v,b.z,prec);slong l=arf_get_si(u,ARF_RND_FLOOR),h=arf_get_si(v,ARF_RND_CEIL);
 arf_clear(u);arf_clear(v);return "["+to_string(l)+","+to_string(h)+"]e-12";
}
struct Sol{
 R y[N],err,eq,po,hi,lo,sec0,sec1,dt;
 Sol(const R&a,const V&mu){
  R s=root(1-a*a),v=s*s*(1-s)/(4*(1+s)),q=s-v;
  R D[N],U[N],L[N],pi=piR();
  check(0<q,"q");
  for(int j=0;j<N;j++){
   int l=j*2;
   R u=R((l+1)*(l+2))/((2*l+1)*(2*l+3));
   R d=R(l*(l-1))/((2*l+1)*(2*l-1));
   D[j]=l*(l+1)+q+v*(1-u-d);U[j]=v*u;L[j]=v*d;
   if(j<K)y[j]=-(2*l+1)*mu[j]/pi;
  }
  for(int j=1;j<N;j++){
   R r=U[j-1]/D[j-1];D[j]=D[j]-r*L[j];y[j]=y[j]-r*y[j-1];
  }
  for(int j=N-1;j>=0;j--)y[j]=(y[j]-(j==N-1?R(0):L[j+1]*y[j+1]))/D[j];
  R residual=magR(U[N-1]*y[N-1]);
  err=residual/q;
  R e=1,span=err,tail=(2*N*N*residual+v*err)/(6+q);
  for(int j=0;j<N;j++){
   if(j){e=-e*(2*j-1)/(2*j);span=span+magR(y[j]);}
   eq=eq+e*y[j];po=po+y[j];
   if(j>=4)tail=tail+2*j*j*magR(y[j]);
  }
  eq.widen(err);po.widen(err);lo=hi=y[0];hi.widen(span);lo=hi;
  // t=x^2. Quadratic Bernstein ranges of divided differences from each endpoint.
  R A=3*y[1]/2-30*y[2]/8+105*y[3]/16;
  R B=35*y[2]/8-315*y[3]/16,C=231*y[3]/16;
  auto hull=[&](R a,R b,R c){return interval(interval(a,a+b/2),a+b+c).widen(tail);};
  sec0=hull(A,B,C);sec1=hull(A+B+C,B+C,C);dt=hull(A,2*B,3*C);
 }
 R at(const R&x)const{
  R u=1,v=x,s=y[0];for(int j=2;j<=2*(N-1);j++){
   R z=((2*j-1)*x*v-(j-1)*u)/j;u=v;v=z;if(!(j%2))s=s+v*y[j/2];
  }return s.widen(err);
 }
};
struct Cubic{
 R left,right;V c[4];
 Cubic(const Table&r,int j){
  left=r[j].a;right=r[j+1].a;int m=max(0,min(j-1,int(r.size())-4));
  for(int i=m;i<m+4;i++){
   R b[4];b[0]=1;
   for(int k=m;k<m+4;k++)if(i!=k){
    for(int p=3;p>=0;p--)b[p]=(b[p]*(left-r[k].a)+(p?b[p-1]:R(0)))/(r[i].a-r[k].a);
   }
   for(int p=0;p<4;p++)for(int l=0;l<K;l++)c[p][l]=c[p][l]+r[i].mu[l]*b[p];
  }
 }
 V get(R a,bool deriv=false) const {
  R x=a-left;V v;
  for(int i=0;i<K;i++)v[i]=deriv?c[1][i]+x*(2*c[2][i]+3*x*c[3][i]):c[0][i]+x*(c[1][i]+x*(c[2][i]+x*c[3][i]));
  return v;
 }
};
string run(string label,Table T){
 ostringstream out;out<<label;
 if(T.size()==1){
  auto k=T[0];Sol s(k.a,k.mu);
  out<<"\t"<<s.po.str(14)<<"\t"<<s.eq.str(14)<<"\t"<<bounds(s.hi)<<"\t"<<s.err.str(4)<<"\t"<<bounds(s.dt);
  if(label=="pg D 0.872700"){
   check(0<s.dt&&0<s.po&&s.eq<0,"mixed signs");
   R l=0,h=90;for(int j=0;j<42;j++){R m=(l+h)/2,x;
    R angle=piR()*m/180;arb_cos(x.z,angle.z,prec);
    R z=s.at(x);if(0<z)l=m;else{check(z<0,"cap");h=m;}
   }out<<"\tcap_deg "<<interval(l,h).str(13);
  }
  if(label.substr(0,8)=="scalar D")check(s.hi<0||0<s.lo,"scalar uniform sign");
  if(label.find(" Q ")!=string::npos)check(s.hi<0,"Q outside");
  return out.str();
 }
 if(label=="scalar exclusion"){
   check(T.size()==3,"samples");R a=interval(T[0].a,T[2].a);V m;
   // Centre before taking the interval to use partition of unity.
   for(int u=0;u<K;u++){
    m[u]=T[1].mu[u];
    for(int i:{0,2}){
     int k=2-i;
     m[u]=m[u]+(T[i].mu[u]-T[1].mu[u])*(a-T[1].a)*(a-T[k].a)/((T[i].a-T[1].a)*(T[i].a-T[k].a));
    }
   }
   Sol s(a,m);check(s.hi<0,"disputed window");return label+"\t"+bounds(s.hi);
 }
 check(T.size()==9,"grid");
 vector<Cubic> piece;R da;
 for(int j=0;j<8;j++){
  piece.emplace_back(T,j);auto &p=piece.back();R a=interval(p.left,p.right);
  Sol S(a,p.get(a)),Sa(a,p.get(a,true));
  R s=root(1-a*a),v=s*s*(1-s)/(4*(1+s));
  R qa=a/s*(1+magR((2*s-2*s*s-2*s*s*s)/(4*pw(1+s,2))));
  R slope=Sa.hi;slope.widen(qa*magR(S.hi)/(s-v));
  check(0<slope,"positive spin slope");da=j?interval(da,slope):slope;
  check(p.get(a,true)[0]<0,"area monotonicity");
 }
 R results[3];bool increasing=label.substr(0,6)!="scalar"&&label.substr(0,6)!="photon";
 for(int i=0;i<3;i++){
  auto val=[&](R a,V w){if(i==1)return -w[0];Sol s(a,w);return i==0?s.po:s.eq;};
  int j=0;
  while(j<8&&val(T[j+1].a,T[j+1].mu)<0)j++;
  check(j<8,"no bracket");auto &p=piece[j];
  R l=p.left,r=p.right;check(val(l,p.get(l))<0&&0<val(r,p.get(r)),"end signs");
  for(int k=0;k<32;k++){
   R m=(l+r)/2,f=val(m,p.get(m));if(f<0)l=m;else{check(0<f,"root resolution");r=m;}
  }
  R a=interval(l,r);results[i]=a;out<<"\t"<<a.str(14);
  if(i!=1){
   Sol s(a,p.get(a));R sec=i==0?s.sec1:s.sec0;
   check(increasing?0<sec:sec<0,"all angles");
   out<<"\t"<<bounds(sec);
  }
 }
 check(increasing?(results[0]<results[1]&&results[1]<results[2]):(results[2]<results[1]&&results[1]<results[0]),"area order");
 out<<"\t"<<bounds(da);return out.str();
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);string name,t,a,z;map<string,Table> data;
 while(cin>>name>>t>>a){
  Knot q;q.a=R(a);for(auto &u:q.mu){cin>>z;u=R(z);}
  if(name=="scalar"&&t=="D"&&a>="0.871800"&&a<="0.873700")data["scalar exclusion"].push_back(q);
  data[name+" "+t+((t=="Q"||t=="D")?" "+a:"")].push_back(q);
 }
 vector<pair<string,Table>> tasks(data.begin(),data.end());
 atomic<size_t> next{0};vector<thread> pool;vector<string> ans(tasks.size());
 for(int i=0;i<atoi(argv[2]);i++)pool.emplace_back([&]{
  for(size_t j;(j=next++)<tasks.size();)ans[j]=run(tasks[j].first,tasks[j].second);
  flint_cleanup();
 });
 for(auto &t:pool)t.join();
 for(auto&s:ans)cout<<s<<"\n";return 0;
}
