#include "flux.hpp"
#include "match.hpp"
namespace radial {
struct Box {I x,L,z,d;};
struct Search{
 int m;
 Mesh mesh{16};
 int closed=0,opens=0,tests=0,flux=0,pruned=0,dual=0,cap=0;
 long steps=0;
 int depthmax,tail=0;
 unsigned long path=1;
 double goal;
 ostringstream residual;
 bool open(int upper){
   opens++;
   cap=max(upper,cap);
   residual<<" "<<path<<":"<<upper;
   return false;
 }
 bool visit(Box t,int dep,int upper){
  auto [x,L,z,d]=t;
  Params p(m,x,L,z,I(1.72440400089e-7,1.500000001e-6));
  if(!p.valid){pruned++;return true;}
  if(dep<=11 || d.h>0.32){
   flow::Box box{m,m,{x.l,x.h},{L.l,L.h},{z.l,z.h}};
   double low=dn(goal*1.72440400089e-7);
   if(box.test(low,1.500000001e-6,dn(1+d.l),dep<=5?8:dep<=10?12:dep<=14?16:24)){flux++;return true;}
  }
  double X=(x.h-x.l)/(1-x.l-x.h),B=(L.h-L.l),Z=(z.h-z.l),W=d.h-d.l;
  double A=X*(m==2?.48:.40);
  B*=L.l<.25?.80:.50;
  W*=m==2?.58:2.2;if(d.l>=.30)W=0;
  Z*=m==2?.43:.31;
  double widest=max({A,B,Z,W});
  if(d.h<=.32 && (widest<.063 || dep>=depthmax)){
   Test test;test.limit=goal;
   Mode q(p,d);
   bool ok=test.run(q,mesh,m==1 && W<.035);
   tests++;steps+=test.steps;
   if(ok){dual+=test.two;tail+=test.tail;closed++;return true;}
   if(test.ratio<9)upper=min(upper,int(up(test.ratio*1724405))+1);
  }
  if((dep>=depthmax && (m==2 || upper<=1999000 || dep>=29)) || tests>60000)return open(upper);
  Box u=t;
  auto split=[](I &a,I &b){a.h=b.l=a.mid();};
  if(d.h>.32 && d.l<.30){t.d.h=u.d.l=.30;}
  else if(widest==A)split(t.x,u.x);
  else if(widest==B)split(t.L,u.L);
  else if(widest==Z)split(t.z,u.z);
  else split(t.d,u.d);
  path*=2;
  bool left=visit(t,dep+1,upper);
  path++;
  bool right=visit(u,dep+1,upper);
  path/=2;
  return left && right;
 }
 string run(int M,int i,int part){
  assert(fegetround()==FE_TONEAREST && feclearexcept(FE_ALL_EXCEPT)==0);
  m=M;depthmax=m==2?29:21;goal=1;
  visit({I(i/256.,(i+1)/256.),I(part/16.,(part+1)/16.),I(m==2?.61999:.43999,1),I(-1.1e-8,3)},4,15000000);
  assert(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
  ostringstream row;
  row<<m<<" "<<i<<" "<<part<<" "<<tests<<" "<<steps<<" "<<closed<<" "<<flux<<" "<<pruned<<" "<<dual<<" "<<tail<<" "<<opens<<" "<<cap<<residual.str();
  return row.str();
 }
};
}
int main(int argc,char**argv){
 assert(argc==2);
 std::istringstream input(argv[1]);
 std::vector<std::array<int,3>> jobs;
 int m,i,p;
 while(input>>m>>i>>p){
  assert((m==1 || m==2) && i>=(m==1?73:90) && i<=126 && p>=0 && p<16);
  jobs.push_back({m,i,p});
 }
 assert(input.eof() && !jobs.empty());
 for(auto &row:grproof::parallel_for_deterministic(jobs.size(),8,[&](size_t k){
   auto [a,b,c]=jobs[k];return radial::Search().run(a,b,c);
 }))std::cout<<row<<"\n";
 flint_cleanup_master();
}
