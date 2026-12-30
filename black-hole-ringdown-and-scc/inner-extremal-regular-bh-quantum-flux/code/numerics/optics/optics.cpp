#include "bulk.hpp"
#include "scales.hpp"
int main(){
 try{
  flint_set_num_threads(1);
  cout<<"FLINT "<<flint_version<<" threads="<<flint_get_num_threads()<<endl;
  for(int b:{256,512}){
   bits=b;
   for(int p=2;p<=6;p++){free_fall(p);clock_test(p);}
   asymptotic();
   for(int n:{8,64,256})for(int u:{25,100,200})strip_point(n,u);
  }
  for(int b:{256,512}){bits=b;for(int d:{4,8})fluxIE(d);}
  flint_cleanup_master();
 }catch(exception& e){cerr<<e.what()<<endl;return 1;}
}
