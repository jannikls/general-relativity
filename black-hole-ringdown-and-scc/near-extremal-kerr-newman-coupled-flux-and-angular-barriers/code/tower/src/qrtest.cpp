// Second solver, adapted from matching.inc with an independent exterior trace.
#include "check.inc"
#include <iostream>
#include <iomanip>
#include <thread>
int main(int argc,char **v){
 if(argc!=4 || !getenv("NT") || !getenv("CAP"))return 1;
 int k=atoi(v[1]),lo=atoi(v[2]),hi=atoi(v[3]);
 if(k<0 || k>2 || lo<3 || hi<lo)return 2;
 R q=k==0?.5L:k==1?.05L:std::sqrt(.99995L);
 R a=k==2?.005L:.6L,w=k==0?.4L:k==1?.5L:.01L;
 int m=k==1?2:1;
 std::cout<<std::setprecision(16);
 for(int L=lo;L<=hi;L++){
    auto z=local(a,q,m,w,L,{2});
    std::cout<<"qr "<<k<<" "<<L<<" "<<getenv("NT")<<" "<<getenv("CAP")<<" "<<z.outer<<" "<<z.GU[0]<<" "<<z.outer/z.GU[0]-1<<" "<<z.dev<<std::endl;
 }
}
