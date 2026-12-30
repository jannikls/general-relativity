#include "corners.hpp"
int main(int argc,char** argv){
 try{
    check(argc==3,"args");prec=stoi(argv[1]);flint_set_num_threads(1);
    cout<<"Arb "<<prec<<" FLINT "<<FLINT_VERSION<<endl;
    string mode=argv[2];check(prec==256||prec==512,"precision");
    check(mode=="all"||mode=="points"||mode=="box"||mode=="joint"||mode=="strip","mode");
    if(mode=="all"||mode=="box")rectangle();
    if(mode=="all"||mode=="points"){center();samples();}
    if(mode=="all"||mode=="strip")critical();
    if(mode=="all"||mode=="joint")jointRoot();
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<endl;return 1;}
 flint_cleanup();
}
