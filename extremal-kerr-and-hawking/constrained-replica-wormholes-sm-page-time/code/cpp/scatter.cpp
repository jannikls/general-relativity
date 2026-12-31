#include "flux.hpp"
using namespace flux;
void samples(Mode m){
  for(int v:{1,5,12,23}){
    R w=frac(v,10);
    R a=wave::gamma(m,w,true),b=wave::gamma(m,w,false);
    require(a>0 && a<1 && arb_overlaps(a.v,b.v),"transmission check");
    record("T_"+std::to_string(v),a,94);
    if(m.spin==4){
      R z=wave::gamma(m,w,true,true);
      require(arb_overlaps(a.v,z.v)&&abs(a-z)<R("1e-25"),"Darboux");
      record("Z_"+std::to_string(v),z,94);
    }
  }
}
int main(int argc,char **argv){
  require(argc==4,"bits twice_spin index");
  precision=std::stoi(argv[1]);require(precision==256||precision==512,"precision");
  flint_set_num_threads(1);
  int s=std::stoi(argv[2]),l=std::stoi(argv[3]);
  require(s==0||s==1||s==2||s==4,"spin");
  require(l>=s/2&&l<=10,"angular index");
  if(l<10){samples({s,l}); mode({s,l});}
  else rest(s);
  flint_cleanup();
}
