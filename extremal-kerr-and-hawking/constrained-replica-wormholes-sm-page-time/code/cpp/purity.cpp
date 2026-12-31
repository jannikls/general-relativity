#include "purity.hpp"
int main(int argc,char **argv){
  require(argc==4,"usage: bits twice_spin index");
  flint_set_num_threads(1);
  precision=std::stoi(argv[1]);
  int s=std::stoi(argv[2]),l=std::stoi(argv[3]);
  require(precision==256||precision==512,"precision");
  require((s==0||s==1||s==2||s==4)&&l>=s/2&&l<=7,"index");
  flux::mode({s,l});
  flint_cleanup();
}
