#include "gp.hpp"
#include <fstream>
void audit(){
    ifstream in("data.txt");
    int id;string h,H,P;
    while(in>>id>>h>>H>>P)if(id==330){
        State t=germ(err(num(H.c_str()),two(-187)),err(num(P.c_str()),two(-187)),2,1,44);
        for(int i=0;i<800;i++){
            B v=speed(t.r,t.y),d;
            double h=min(.024,.10*dbl(t.r-a()));
            auto f=field(t.r,t.y);
            if(v.pos()){
                B time=-f.T/v;
                if(lt(time,two(-38))){
                    auto c=corner(t,0);
                    B dr=span(0,upper(2*time)),r=t.r+dr;
                    B q=err(t.y[2],mag(t.y[2])/10000),p=t.y[1]+dr*q;
                    B W=5*(r+3)*(r*(6-r)*(2*r+3)*q-(63+r*(27-r))*p)/1728;
                    B b=9*sqr(r-2)*W/(4*r*(6-r)*(13*r-18)/768*speed(r,{0,p,q}));
                    require(lt(-f.T,c.s)&&lt(mag(c.gamma),B(1)/20)&&lt(b,B(9)/10),"lower barrier");
                    cout<<"330 s/t > 1 beta < 0.9 abs_gamma < 0.05"<<endl;
                    return;
                }
                h=min(h,.10*dbl(time));
            }
            arb_set_d(d.v,h);pointStep(t,d,44,-1);
        }
    }
    throw runtime_error("missing slope");
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");
    flint_set_num_threads(1);bits=stoi(argv[1]);require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;audit();cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<endl;return 1;}
 flint_cleanup();
}
