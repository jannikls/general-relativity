#include "kn_neutral_cert.cpp"
using namespace grproof;
int main(int argc,char**argv){
 try{
  require(argc==2,"shard index");int id=std::stoi(argv[1]);require(id>=0&&id<16,"id");
  Precision bits(112);
  auto grid=neutral::mesh(112);
  auto rows=parallel_for_deterministic(52,8,[&](size_t k){
   int m=1+static_cast<int>(k)/4,job=k%4;
   int spin[]={0,10,20,30,40,50,60,65,70,78,85,90,95,100};
   int A=job==3?spin[m]:100,j=job==3?m:m+job;
   Arb a=Arb(A)/100,limit=a/(1+a*a);
   // Normalized by H_max. Resolve the first 1/128 by geometric subdivision.
   auto endpoint=[](int i){return i==0?Arb(0):i<=17?Arb(1)/power(2,24-i):Arb(i-16)/128;};
   std::string status;
   for(int i=id;i<144;i+=16){
    bool ok=neutral::prove(grid,m,limit*endpoint(i),limit*endpoint(i+1),Arb("1.72e-7"),a,j);
    status+=ok?'E':'O';
   }
   std::ostringstream s;s<<id<<" "<<m<<" "<<j<<" "<<A<<" "<<job<<" "<<status;
   return s.str();
  });
  for(auto& row:rows)std::cout<<row<<"\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
 flint_cleanup_master();
}
