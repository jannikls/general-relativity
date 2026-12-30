// Additional reference shots, with the predictors regenerated on each replay.
#include "gs.hpp"
#include <fstream>
void runSample(Point x,int code){
    x.push_back(-code*sqr(pi())/10000);
    for(int j=0;j<4;j++)x=Newton(x,3,j==3?87:49);
    auto y=inclusion(x,3,85);
    for(int j=0;j<2;j++)Map(j,y).run(0,0,45,true);
    auto a0=field(0,{y[0],y[3],rootQ(y[0],y[3],1)},1);
    auto ga=field(a(),{y[1],y[2],rootQ(y[1],y[2],2)},2);
    State t=germ(y[1],y[2],2,1,55);
    auto c=approach(t,55,code==349?1:0,two(-57));
    if(code==349)require(lt(c.exponent,1),"singular");
    else require(lt(1,c.exponent)&&lt(c.s,0),"finite");
    cout<<"row "<<code<<" "<<decimal(y[0]/sqr(pi()),21)<<" "<<decimal(a0.Q/a0.k,10)<<" "<<decimal(ga.Q/ga.k,10)
        <<" "<<decimal(c.rc,12)<<" "<<decimal(c.exponent,12)<<" "<<steps<<endl;
}
void references(){
    auto t=germ(299*sqr(pi())/10000,-364*sqr(pi())/10000,1,1,65);
    to(t,two(-15),65);
    cout<<"table_germ";
    for(auto& u:t.y)cout<<" "<<decimal(u/sqr(pi()),25);
    cout<<endl;
    ifstream in("data.txt");string h,H,p;int code;
    while(in>>code>>h>>H>>p)if(code==364){
        // Use the cube validated by map at this identical slope.
        B b=two(-187);
        B h0=err(num(h.c_str()),b),h1=err(num(H.c_str()),b),p1=err(num(p.c_str()),b);
        B q=rootQ(h1,p1,2),lam=field(a(),{h1,p1,q},2).Q/field(a(),{h1,p1,q},2).k;
        B z=predict(Coeff(a(),1,2),{h1,p1,q},1,1,2,lam)[2][1];
        cout<<"reference";
        for(auto& v:{h0,h1,p1,q,lam,z})cout<<" "<<decimal(v,26);
        cout<<endl;return;
    }
    throw runtime_error("reference jet");
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");flint_set_num_threads(1);bits=stoi(argv[1]);
    require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;references();
    runSample({num(".262108859034928"),num("-.1656314281434963"),num("-.3534094344003568")},349);
    runSample({num(".24866674608882736"),num("-.14279265670504754"),num("-.3244030568618054")},313);
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
