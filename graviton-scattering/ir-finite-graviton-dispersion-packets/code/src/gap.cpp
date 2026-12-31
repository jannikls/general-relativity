// Separate executable, reusing the checked real-ball operations and spin sum.
#define main table_program
#include "verify.cpp"
#undef main
// Decide the two edges by fifth powers. +1 feasible, -1 excluded, 0 unresolved.
int classify(R q,R x,R b,R S){
    R y=q*q, u=powi(y,4), t=9-5*x*u*y;
    if(arb_is_negative(t.v))return -1;
    if(!arb_is_nonnegative(t.v))return 0;
    R lo=powi(t/9,4)-powi(1-4*u*b/9,5);
    R hi=S*powi(t,4)-powi(4*u*(b-R(1)/2)-9,5);
    if(arb_is_negative(lo.v)||arb_is_negative(hi.v))return -1;
    if(arb_is_nonnegative(lo.v)&&arb_is_nonnegative(hi.v))return 1;
    return 0;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    P=std::atoi(argv[1]); if(P!=256 && P!=512)return 2;
    flint_set_num_threads(1);
    R S=spin_sum(false)+spin_sum(true);
    int examples[][2]={{0,1000},{1,2},{100,400},{900,1400},{1000,1200},{0,900},{2500,3500}};
    printf("# bits=%ld flint=%s threads=1\n",long(P),FLINT_VERSION);
    for(auto &ex:examples){
        R x=R(ex[0])/1600,b=R(ex[1])/1600, l=1,r=8;
        test(classify(l,x,b,S)==1 && classify(r,x,b,S)==-1,"bracket");
        for(int i=0;i<150;++i){
            R mid=(l+r)/2;
            int k=classify(mid,x,b,S);
            test(k!=0,"ambiguous sign");
            if(k==1)l=mid;else r=mid;
        }
        test(classify(l,x,b,S)==1 && classify(r,x,b,S)==-1,"final bracket");
        R interval;arb_union(interval.v,l.v,r.v,P);
        report("X"+std::to_string(ex[0])+"_B"+std::to_string(ex[1]),interval);
    }
    puts("# PASS");
    return 0;
}
