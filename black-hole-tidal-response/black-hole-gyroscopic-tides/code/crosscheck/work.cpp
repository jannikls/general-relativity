#include "formal.hpp"
#include <fstream>
#include <sstream>
int main(){
    flint_set_num_threads(1);
    ifstream in("original.dat");
    string a,b,c;int n=0;
    while(cin>>a>>b>>c){
        Legs z={Leg(a),Leg(b),Leg(c)};
        for(Rates r:{Rates{1,1,1},Rates{1,2,-1},Rates{0,0,1},Rates{1,0,0},Rates{0,1,0}})strong(z,r);
        if(n++<18){
            string token;R x[4];
            for(auto& y:x){
                in>>token;stringstream s(token);long i,j;char slash;
                s>>i;if(s>>slash>>j)y=R(i,j);else y=R(i);
            }
            same(x[0],stf(z));
            Rates m={R(z[0].m,4),R(z[1].m,4),R(z[2].m,4)};
            auto F=strong(z,m);
            R sum;
            for(int i:{0,1,2}){
                sum=sum+m[i]*x[1+i];
                same(F[i],4*(x[1+(i+2)%3]-x[1+(i+1)%3]));
            }
            same(sum,0);
        }
    }
    assert(n==39);
    cout<<"arbitrary rates "<<5*n<<" matched torque 18 enclosures "<<tested<<endl;
    flint_cleanup_master();
}
