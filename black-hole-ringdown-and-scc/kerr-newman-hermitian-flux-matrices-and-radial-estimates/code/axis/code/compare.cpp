#define main interval_test_driver
#include "exact.cpp"
#undef main
int main(int argc,char**argv){
    prec=stoi(argv[1]);
    for (long sign:{1,-1}) for(long w:{20,2000}) for(long r5:{11,15,30}) {
        J e=B(1)/w;
        auto val=potential(B(1)/4,B(1)/2,e,3*e,sign*root(B(229)/9),1,B(r5)/5);
        // Here the frequency scale n=omega, lambda/omega=sign*sqrt(25+4/9).
        char* mid=arb_get_str(val.W.a,38,ARB_STR_NO_RADIUS);
        cout<<sign<<" "<<w<<" "<<r5<<" "<<mid<<endl;
        flint_free(mid);
        require(arb_rel_accuracy_bits(val.W.a)>120,"not enough relative accuracy");
    }
}
