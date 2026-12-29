#include "flux.hpp"
int main(int argc,char**argv){
 try{
  using namespace flow;
  require(argc==2,"input");
  Precision bits(128);
  std::istringstream input(argv[1]);
  Row r;std::vector<Row> rows;
  while(input>>r.id>>r.m>>r.j>>r.x>>r.y>>r.cap){
   require(r.m>0&&r.m<=12&&r.j>=r.m&&r.j<=r.m+1&&r.x>0&&r.x<r.y&&r.y<=.5&&r.cap>goal,"row");
   rows.push_back(r);
  }
  require(!rows.empty()&&input.eof(),"incomplete input");
  for(auto& line:parallel_for_deterministic(rows.size(),8,[&](size_t i){
    return check(rows[i]);
  }))std::cout<<line<<"\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
 flint_cleanup_master();
}
