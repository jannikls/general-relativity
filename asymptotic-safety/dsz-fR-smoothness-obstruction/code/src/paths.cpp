// Independently check the trace signs over the whole real matching boxes.
// Include both sides of each section, on a coarser Taylor mesh in degree.
#include "gs.hpp"
#include <fstream>
void signs(Point x,int dim,int precision){
    for(int i=0;i<dim;i++)x[i]=err(x[i],two(-precision));
    if(dim==3&&precision==159)x[3]=err(x[3],two(-162));
    if(dim==6)movableDisk(x[4],x[5],two(-21),0);
    for(int i=0;i<(dim==3?2:4);i++){
        Map g(i,x);
        g.run(0,0,45,true);
    }
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");
    flint_set_num_threads(1);bits=stoi(argv[1]);require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;
    int count=0;
    for(bool pairs:{false,true}){
        ifstream f(pairs?"pairs.txt":"data.txt");
        string h,H,p;int code;
        while(f>>code>>h>>H>>p){
            B v=-code*sqr(pi())/(pairs?1000000:code>999?1000000000:10000);
            signs({num(h.c_str()),num(H.c_str()),num(p.c_str()),v},3,187);
            count++;
        }
        require(count==(pairs?22:18),"samples");
    }
    ifstream f("critical.txt");Point u(4);
    for(auto& x:u){string s;f>>s;require(bool(f),"critical");x=num(s.c_str());}
    signs(u,3,159);
    signs(isolated(),6,194);
    cout<<"negative traces 22 samples 1 critical strip 1 joint root sections 50 steps "<<steps<<endl;
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
