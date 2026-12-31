#include "limits.hpp"
#include "direct.hpp"
#include "profile.hpp"
int main(int argc,char** argv){
    try{
        cout<<unitbuf;check(argc==2,"bits");prec=stoi(argv[1]);check(prec==256||prec==512,"prec");
        cout<<"FLINT "<<flint_version<<" bits "<<prec<<"\n";
        tradeoff();profiles();direct();
        cout<<"PASS\n";
    }catch(const exception& e){cerr<<"FAIL "<<e.what()<<"\n";return 1;}
    flint_cleanup_master();
}
