#include "kn_neutral_cert.cpp"
using namespace grproof;
int main(int argc,char**argv){
 try{
  require(argc==2,"shard index");int j=std::stoi(argv[1]);require(j>=0&&j<16,"shard");
  Precision bits(112);
  auto grid=neutral::mesh(96),fine=neutral::mesh(192);
  auto bins=parallel_for_deterministic(64,8,[&](size_t k){
   int m=static_cast<int>(k)+1;
   static const char* rates[]={"",".0022",".00175",".0009",".0004",".0002",".0001",
    ".00005",".00002",".00001",".000003",".0000015",".0000006",".0000003"};
   std::string goal=m<14?rates[m]:".000000172";
   int total=m==1?192:96;
   for(int i=j;i<total;i+=16){
    if(!neutral::prove(m==1?fine:grid,m,Arb(i)/(2*total),Arb(i+1)/(2*total),Arb(goal)))
     throw std::domain_error("open m="+std::to_string(m)+" i="+std::to_string(i));
   }
   return "m="+std::to_string(m)+(m==64?"+":"")+" bins="+std::to_string(total/16)+" cap="+goal;
  });
  std::cout<<"shard="<<j<<" step=16\n";
  for(auto& row:bins)std::cout<<row<<"\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
 flint_cleanup_master();
}
