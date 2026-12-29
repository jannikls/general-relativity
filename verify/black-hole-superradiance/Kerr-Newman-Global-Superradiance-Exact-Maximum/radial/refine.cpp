#include "refined.hpp"
using namespace radial;
struct Task{
 Mesh mesh;bool wedge;
 explicit Task(bool w):mesh(w?32:16),wedge(w){}
 int tests=0,dual=0,tail=0;long steps=0;bool open=false;
 void visit(I x,I L,I z,I d,int dep){
 Params p(1,x,L,z,I(1.7244e-7,2.0e-7));
 if(!p.valid || open)return;
 double a=(x.h-x.l)/(1-x.l-x.h)*.48,b=(z.h-z.l)*.5,c=(d.h-d.l)*3.2,f=(L.h-L.l)*(L.l<.2?.86:.40);
 double high=max({a,b,c,f});
 if(wedge){b=(z.h-z.l)*.6;f=0;high=max({a,b,c});}
 if(wedge?dep>=4:high<=.045){
 Test t;Mode q(p,d);tests++;
 bool closed=t.run(q,mesh,true);
 steps+=t.steps;dual+=t.two;tail+=t.tail;
 if(closed)return;
 if(dep>=(wedge?30:23) || tests>=42000){open=true;return;}
 }
 if(a==high){visit(I(x.l,x.mid()),L,z,d,dep+1);visit(I(x.mid(),x.h),L,z,d,dep+1);}
 else if(b==high){visit(x,L,I(z.l,z.mid()),d,dep+1);visit(x,L,I(z.mid(),z.h),d,dep+1);}
 else if(f==high){visit(x,I(L.l,L.mid()),z,d,dep+1);visit(x,I(L.mid(),L.h),z,d,dep+1);}
 else{visit(x,L,z,I(d.l,d.mid()),dep+1);visit(x,L,z,I(d.mid(),d.h),dep+1);}
 }
};
#include <grproof/heun_leaver.hpp>
using Row=std::array<int,11>;
std::string check(Row r){
 assert(fegetround()==FE_TONEAREST && feclearexcept(FE_ALL_EXCEPT)==0);
 auto [i,p,g,x,X,l,L,z,Z,d,D]=r;
 constexpr double unit=1048576;
 assert(89<=i && i<=122 && x<X && l<L && z<Z && d<D && d/unit>.0199 && D/unit<.1);
 Task t(g==2);
 if(g==2)t.visit(I(i/256.,(i+1)/256.),I(0,.000125),I(.78999,1),I(.020,.094),0);
 else t.visit(I(x/unit,X/unit),I(l/unit,L/unit),I(z/unit,Z/unit),I(d/unit,D/unit),0);
 assert(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
 if(g==2)assert(!t.open);
 std::ostringstream s;
 s<<i<<" "<<p<<" "<<g<<" "<<t.tests<<" "<<t.steps<<" "<<t.dual<<" "<<t.tail<<" "<<(t.open?"O":"E");
 return s.str();
}
int main(int argc,char**argv){
 assert(argc==2);
 std::istringstream input(argv[1]);
 std::vector<Row> jobs;
 Row r;
 while(input>>r[0]){
  for(int j=1;j<11;j++)assert(input>>r[j]);
  jobs.push_back(r);
 }
 assert(input.eof() && !jobs.empty());
 for(auto &row:grproof::parallel_for_deterministic(jobs.size(),8,[&](size_t k){return check(jobs[k]);}))std::cout<<row<<"\n";
 flint_cleanup_master();
}
