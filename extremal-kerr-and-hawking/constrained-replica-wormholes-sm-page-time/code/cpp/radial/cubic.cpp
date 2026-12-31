#include "radial.hpp"
int main(int argc,char**argv){
    check(argc==2,"usage: cubic bits");
    setup(argv[1]);
    cout<<"BITS "<<bits<<endl;
    B k=spectrum();
    check(num("0.767657050092100429344004376")<k &&
          k<num("0.767657050092100429344004379"),"nested bracket");
    for(string end:{"376","379"}){
        B a=num("0.767657050092100429344004"+end);
        auto u=solution(a,40);
        string side=end=="376"?"_low":"_high";
        emit("k"+side,a);emit("y"+side,u.u);emit("dy"+side,u.d);
    }
}
