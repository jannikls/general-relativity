// Verify the integer equation first, then test inclusion in a ball made from exact inputs.
#include <fstream>
#include <string>
#include <iostream>
#include <stdexcept>
#include <set>
#include <algorithm>
#include <thread>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpz_mat.h>
static void ensure(bool b, const std::string& msg) { if(!b) throw std::runtime_error(msg); }
static void get(std::istream &in,fmpz_t z) {
  std::string token;
  ensure(bool(in>>token) && fmpz_set_str(z,token.c_str(),10)==0,"missing integer");
}
static void audit() {
  flint_set_num_threads(1);
  std::ifstream in("evidence/minors.txt");
  std::set<std::string> seen;
  int vols=0,neg=0,maxsize=0;
  slong bits[]={256,512},minbits[]={256,512};
  std::string id;
  fmpz_t claimed,actual,volume;
  fmpz_init(claimed); fmpz_init(actual); fmpz_init_set_ui(volume,1);
  arb_t ball;
  arb_init(ball);
  while (in>>id) {
    int n;
    ensure(seen.insert(id).second && bool(in>>n) && n>0 && n<=22,id);
    get(in,claimed);
    maxsize=std::max(n,maxsize);
    fmpz_mat_t mat;
    fmpz_mat_init(mat,n,n);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) get(in,fmpz_mat_entry(mat,i,j));
    fmpz_mat_det(actual,mat);
    ensure(fmpz_equal(actual,claimed)&&!fmpz_is_zero(actual),id+" exact");
    if(fmpz_sgn(actual)<0) ++neg;
    if(id.find("volume")==0) { ensure(id=="volume"+std::to_string(vols++),id); fmpz_mul(volume,volume,actual); }
    arb_mat_t b;
    arb_mat_init(b,n,n);
    arb_mat_set_fmpz_mat(b,mat);
    std::cout<<id<<" "<<n<<" sign "<<fmpz_sgn(actual);
    for(int r=0;r<2;++r){
      arb_mat_det(ball,b,bits[r]);
      ensure(arb_contains_fmpz(ball,claimed)&&!arb_contains_zero(ball),id+" inclusion");
      auto acc=arb_rel_accuracy_bits(ball);
      ensure(acc>bits[r]/2,id+" accuracy");
      minbits[r]=std::min(minbits[r],acc);
      std::cout<<" p"<<bits[r]<<" acc "<<std::min(bits[r],acc);
    }
    std::cout<<'\n';
    arb_mat_clear(b); fmpz_mat_clear(mat);
  }
  ensure(in.eof()&&seen.size()==237&&vols==15,"coverage");
  fmpz_set_str(claimed,"14947574057792078298461958843283506462720000000",10);
  ensure(fmpz_equal(volume,claimed),"volume");
  std::cout<<"PASS FLINT "<<FLINT_VERSION<<" threads "<<flint_get_num_threads()<<" signed "<<seen.size()<<" negative "<<neg<<" maxdim "<<maxsize<<" volumes "<<vols<<" minimum direct det bits "<<minbits[0]<<" "<<minbits[1]<<'\n';
  fmpz_clear(volume); fmpz_clear(actual); fmpz_clear(claimed); arb_clear(ball);
  flint_cleanup();
}
int main(){std::thread single(audit); single.join(); flint_cleanup_master();}
