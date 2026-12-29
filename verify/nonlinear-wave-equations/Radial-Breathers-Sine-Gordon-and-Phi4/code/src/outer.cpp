#include "arb_core.hpp"
#include <map>
#include <iostream>
using namespace ball;
using A=Arb;
using V=std::vector<A>;
void addmul(A& c,const A& a,const A& b){arb_addmul(c.v,a.v,b.v,precision);}
A dot(const V& a,const V& b,int n){
    A c;
    for(int i=0;i<=n;++i)addmul(c,a[i],b[n-i]);
    return c;
}
struct Inner{static void test(A a,A b,const char* s){if(!(a<b))throw std::domain_error(std::string(s)+" "+a.str());}};
A loga(A x){A y;arb_log(y.v,x.v,precision);return y;}
A init;
const char* qstr="4.3373876799769943565221091738417614657452840829707857627618825584159473643993408034227003840547529947029115150841137";
A center(){return init/sqrt(A(2));}
A pole;
A height(){return pole;}
#include "path.hpp"
#include "real.hpp"
void calculate(){
    Precision prec(768);
    init=A(qstr);

    for(int side:{-1,1}){
        auto r=march(init+side*A("1e-113"),76,225);
        A rob=robin(r);
        if(!(0<r.q && r.q<A("1e-33") && -side*rob>A("1e-86")))
            throw std::domain_error("real check "+r.q.str()+" "+rob.str());
    }
    init=inflate(init,A("1e-113"));
    std::cout<<"Q0 "<<init.canonical(110)<<std::endl;
    State u=step({0,init,0},-1,A(1)/16,A(1)/4,230);
    for(int j=0;j<8;++j)u=step(u,-1,A(1)/128,A(5)/128,220);
    for(int j=0;j<12;++j)u=step(u,-1,A(1)/64,A(5)/64,220);
    for(int i=0;i<2200;++i){
        if(u.q>A("1e46")){
            require(abs(u.v/u.q-u.q/sqrt(A(2)))<4,"cone");
            pole=u.r+1/(u.q/sqrt(A(2))+hull(A(-4),A(4)));
            break;
        }
        A B=mid(A("0.55")/u.q);
        u=step(u,-1,B/5,B,220);
    }
    require(pole>A("0.602"),"height");
    std::cout<<"P "<<pole.canonical(88)<<std::endl;
    auto shot=shooting();
    std::cout<<"Z0 "<<shot.canonical(76)<<std::endl;
    auto [z,j]=exterior(shot);
    std::cout<<"CZ "<<z.canonical(69)<<"\nJq "<<j.canonical(69)<<std::endl;
}
int main(){try{calculate();flint_cleanup_master();}catch(std::exception& e){std::cerr<<e.what();return 1;}}
