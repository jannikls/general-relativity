// D of the axis ground state on (a,u) boxes; stdin rows a0n a0d a1n a1d u0n u0d u1n u1d qlo qhi (qhat in 1e-4)
#include "jbox.hpp"
#include <thread>
#include <sstream>
#include <atomic>
struct Cell{long v[8];long q0,q1;};
int main(int argc,char**argv){
  int nt=worker_args(argc,argv),NS=argc>3?integer_arg(argv[3]):20;check(NS>0,"step");std::vector<Cell> c;Cell x;
  check(prec==256||prec==512,"precision");fprintf(stderr,"FLINT %s bits %ld workers %d step %d/1000\n",FLINT_VERSION,prec,nt,NS);
  std::string line;
  while(std::getline(std::cin,line)){
    std::istringstream input(line);
    for(long &part:x.v)check(bool(input>>part),"short job");
    check(bool(input>>x.q0>>x.q1) && (input>>std::ws).eof(),"job fields");
    for(int j=1;j<8;j+=2)check(x.v[j]>0,"denominator");
    check(x.q0<=x.q1 && x.v[4]>0 && x.v[6]>0,"job domain");
    c.push_back(x);
  }
  check(!c.empty() && std::cin.eof() && !std::cin.bad(),"job stream");
  std::vector<std::string> out(c.size());std::atomic<int> nx{0};
  auto rat=[](long n,long d){A r;arb_set_si(r.a,n);arb_div_si(r.a,r.a,d,prec);return r;};
  auto work=[&](){for(;;){int i=nx++;if(i>=(int)c.size())break;auto&k=c[i];DOut o;o.ok=false;
    double e0=dbl(rat(k.v[0],k.v[1])+rat(k.v[2],k.v[3]))/2/sqrt(dbl(rat(k.v[4],k.v[5])+rat(k.v[6],k.v[7]))/2)/2; // eps/2 at the centre (d=1)
    struct Cf{int n;double r,psi;bool el;};Cf cf[3]{}; int count=3;
    if(e0<.06){count=2;cf[0]={16,.111,45,false};cf[1]={16,.14,45,false};}
    else if(e0<.16){cf[0]={16,.1,60,false};cf[1]={14,.1,70,false};cf[2]={14,.62*e0,70,true};}
    else {cf[0]={14,.4*e0,65,true};cf[1]={14,.55*e0,70,true};cf[2]={12,.3*e0,60,true};}
    for(int j=0;j<count;++j){auto&z=cf[j];DOut p=jbox(rat(k.v[0],k.v[1]),rat(k.v[2],k.v[3]),rat(k.v[4],k.v[5]),rat(k.v[6],k.v[7]),hull(rat(k.q0,10000),rat(k.q1,10000)),z.n,z.r,z.psi,z.el,NS/1000.);if(p.ok&&(!o.ok||low(o.D)<low(p.D)))o=p;if(!p.ok&&!o.ok)o.why=p.why;if(o.ok&&o.maxrad<.2)break;}
    char buf[200];if(o.ok)snprintf(buf,200,"%.17g %.17g %.3g",arf_get_d(arb_midref(low(o.D).a),ARF_RND_DOWN),arf_get_d(arb_midref(up(o.D).a),ARF_RND_UP),o.maxrad);else snprintf(buf,200,"fail %s",o.why);out[i]=buf;
    if(i%250==0)fprintf(stderr,"job %d of %zu\n",i,c.size());}flint_cleanup();};
  std::vector<std::thread> th;for(int j=1;j<nt;j++)th.emplace_back(work);work();for(auto&z:th)z.join();for(auto&s:out)puts(s.c_str());
}
