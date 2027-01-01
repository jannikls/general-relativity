#include "transfer.inc"
#include <thread>
#include <atomic>
#include <limits>
#include <stdexcept>
#include <iomanip>
#include <iostream>
// Composite Legendre rule in sigma, distinct from the original mesh in w.
// Resolve both horizon zeros explicitly. Accumulate in fixed order.
struct Node {int m; R s,w;};
int main(int argc,char **v) {
 if(argc<2) return 1;
 std::vector<R> views{2,1,0,1/std::sqrt(R(3))};
 std::cout << std::setprecision(12);
 if(std::string(v[1])=="compare"){
   if(argc!=7)return 2;
   R a=strtold(v[2],0),q=strtold(v[3],0),w=strtold(v[5],0);
   int m=atoi(v[4]),l=atoi(v[6]);
   auto o=local(a,q,m,w,l,views);
   SY solver(a,q,m,w,1,l,getenv("NT")?atoi(getenv("NT")):0);
   C e,g,b;solver.flux(e,g,b,-1,999);
   std::cout<<a<<" "<<q<<" "<<m<<" "<<w<<" "<<l<<" "<<g.real()<<" "<<o.GU[0]<<" "<<g.real()/o.GU[0]-1<<" "<<o.dev<<" "<<e.real()<<" "<<o.E[0]<<"\n";return 0;
 }
 if(argc!=9)return 3;
 R d=strtold(v[1],0),z=strtold(v[2]+(v[2][0]=='L'),0);
 R alpha=v[2][0]=='L'?z/std::sqrt(1-z*z):z,a=alpha*d,Q=std::sqrt(1-d*d-a*a);
 int hi=atoi(v[3]),mm=atoi(v[4]),n=atoi(v[5]),nt=atoi(v[8]);
 if(nt<1||nt>4||mm>hi||hi<2)return 4;
 R tail=strtold(v[6],0),step=strtold(v[7],0),Ap=(1+d)*(1+d)+a*a,Am=Ap-4*d;
 std::vector<Node> nodes;
 std::vector<R> xs,weights;gl(n,xs,weights);
 for(int m=-mm;m<=mm;++m){
   R p=std::max(R(0),m*alpha/Am),q=std::max(R(0),m*alpha/Ap);
   auto segment=[&](R l,R r){
     if(r<=l)return;
     int k=std::ceil((r-l)/step); R half=(r-l)/(2*k);
     for(int i=0;i<k;++i)for(int j=0;j<n;++j)
       nodes.push_back({m,l+half*(2*i+1+xs[j]),half*weights[j]});
   };
   segment(0,q);segment(q,p);segment(p,p+tail/Am);
 }
 std::vector<Out> values(nodes.size());
 std::atomic<size_t> next{0};
 auto worker=[&](){
   for(size_t i;(i=next++)<nodes.size();){
     auto r=nodes[i]; values[i]=local(a,Q,r.m,r.s*d,hi,views);
   }
 };
 std::vector<std::thread> pool;
 for(int k=1;k<nt;++k)pool.emplace_back(worker);
 worker();for(auto& t:pool)t.join();
 R dev=0,scale=1/(4*Am*std::pow(d,9));
 std::vector<std::vector<R>> sums(2*mm+1,std::vector<R>(views.size()));
 std::vector<R> all(views.size());
 for(size_t i=0;i<nodes.size();++i){
   const auto&r=nodes[i];dev=std::max(dev,values[i].dev);
   for(size_t j=0;j<views.size();++j){
     R term=values[i].E[j]*r.w*scale;
     if(!std::isfinite(term))throw std::runtime_error("nonfinite integrand");
     sums[r.m+mm][j]+=term; all[j]+=term;
   }
 }
 std::cout<<"sum "<<d<<" "<<alpha<<" "<<alpha/std::sqrt(1+alpha*alpha)<<" "<<hi<<" "<<mm<<" "<<n<<" "<<tail<<" "<<step<<" "<<nodes.size()<<" "<<dev;
 for(auto t:all)std::cout<<" "<<t;
 std::cout<<"\n";
 if(getenv("DETAIL"))for(int m=-mm;m<=mm;++m){
   std::cout<<"mode "<<m;
   for(auto t:sums[m+mm])std::cout<<" "<<t;
   std::cout<<"\n";
 }
}
