#include "core.hpp"
using namespace collapse;
int main(){
    Precision bits(352);
    disk=true;
    V p=background(0,0,252);
    for(auto &t:p)cout<<"trace "<<t.get().canonical(26)<<endl;
    for(int sign:{-1,1}){
        T s=A("0.35215633033616426953531")+sign*A("1e-14"),det;
        N=245;V y=mode(0,p,s,det);
        A z=3;
        for(A goal:{A(4096),A(55000000000L)}){
            while(z<goal){
                A next=z*3/2;
                if(!(next<goal))next=goal;
                N=z<5?144:106;
                tape.clear();Chart b(2,0,y[5],y[6],(next-z)/(next+z),z);
                solve_bg(b);geometry(b);
                auto R=matrix(b,s);y.resize(5);
                y=flow(b,R,y,1);
                y.push_back(b.a.val());y.push_back(b.Y[1].val());z=next;
            }
        }
        A b=rat(4)*y[0].norm()+rat(5)*(y[1]+rat(353)*y[0]).norm()+rat(133)*y[2].norm()+rat(4)*y[4].norm();
        A j=(y[2]+y[3]).get();
        cerr<<j.str(18)<<" "<<b.str(10)<<endl;
        require(sign*j>b,"Newton bracket");
        cout<<"newton "<<sign<<" "<<j.canonical(19)<<" "<<b.canonical(19)<<endl;
    }
    tape.clear();tape.shrink_to_fit();flint_cleanup_master();
}
