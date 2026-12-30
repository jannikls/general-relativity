#include "nhkn.hpp"
#include "ghost.hpp"
#include "counts.hpp"
int main(int argc,char**argv){
 try {
  check(argc==2,"precision");prec=stoi(argv[1]);check(prec==256||prec==512,"precision");
  flint_set_num_threads(1);
  cout<<"BITS "<<prec<<" FLINT "<<FLINT_VERSION<<endl;
  counts::run(); ghost::run(); nhkn(); band(); radial::tower();
  cout<<"COMPLETE"<<endl;
 }catch(const exception &e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 flint_cleanup_master();
}
