#include "flux.hpp"
int main(int argc,char**argv){
 try {
  using namespace flow;
  require(argc==2,"input");
  std::istringstream input(argv[1]);
  int id,m,j,i,h;
  while(input>>id>>m>>j>>i>>h){
   require((m==1 || m==2)&&j==m&&h==i+1,"key");
   double x=i/256.,y=h/256.,G=up(1.5e-6);
   double cut=up(m==1?.44:.62);
   require(visit({m,j,{x,y},{0,1},{0,cut}},goal,G,ramp(m*x,G),0),"spin");
   std::cout<<id<<" "<<m<<" "<<i<<" OK\n";
  }
  require(input.eof(),"input");
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
 flint_cleanup_master();
}
