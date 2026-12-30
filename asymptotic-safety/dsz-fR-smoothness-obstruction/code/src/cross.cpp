#include "six.hpp"
void test(){
    auto x=inclusion(isolated(),6,86);
    cout<<"seams 1.25 2.56 radius 2^-194 image < 0.5"<<endl;
    cout<<"root";for(auto& u:x)cout<<" "<<decimal(u,43);
    cout<<endl<<"phi "<<decimal(x[0]/sqr(pi()),27)<<" "<<decimal(x[3]/sqr(pi()),27)<<endl;
    B Q=rootQ(x[1],x[2],2);
    auto f=field(a(),{x[1],x[2],Q},2);
    cout<<"lambda "<<decimal(f.Q/f.k,23)<<" beta "<<decimal(beta(x[4]),23)<<endl;
    cout<<"seam_steps "<<steps<<endl;
    steps=0;six(reach(x));cout<<"right_steps "<<steps<<endl;
}
int main(int argc,char** argv){
 try{
 require(argc==2,"bits");
 flint_set_num_threads(1); bits=stoi(argv[1]);
 require(bits==256||bits==512,"precision");
 cout<<"precision "<<bits<<endl;
 test();cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
