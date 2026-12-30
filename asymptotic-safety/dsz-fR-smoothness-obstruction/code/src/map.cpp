#include "gs.hpp"
#include <fstream>
Collision lowCorner(State t){
    B R=t.r;auto f=field(R,t.y);B T=-f.T,S=-f.S;
    B h0=t.y[0],p0=t.y[1],q0=t.y[2];
    B dr=upper(2*T/speed(R,t.y));
    B r=span(R,R+dr),D=9*sqr(r-2)/4,k=r*(6-r)*(13*r-18)/768;
    B M=upper(5/D),q=span(q0,M);
    B p=p0+span(0,dr)*q,h=h0+span(0,dr)*p;
    B top=-2*h+(5*r/2-3)*p;
    B W=5*(r+3)*(r*(6-r)*(2*r+3)*q-(63+r*(27-r))*p)/1728;
    B C=((41*r*r+312*r-756)*q-8*(21+r)*p)/1536,L=4*h-2*r*p;
    B v=speed(r,{h,p,q});
    require(T.pos()&&S.pos()&&D.pos()&&k.pos()&&W.pos()&&C.pos()&&lt(L,0)
        &&lt(0,q0)&&lt(q0,M)&&lt(top,D*M)&&v.pos()&&lt(T/v,dr),"low tube "+show(R)+" "+show(top));
    B rc=R+T/v;
    B gamma=(p/2+(6-2*r)*q-D*(C-L*span(0,upper(top)))/k)/v;
    require(gamma.pos()&&lt(beta(rc),1),"low gamma "+show(gamma));
    return {rc,beta(rc),S,v,gamma};
}
Collision shot(Point x,int code,int n){
    State t=germ(x[1],x[2],2,1,n);
    for(int j=0;j<1500;j++){
        F f=field(t.r,t.y);
        B v=speed(t.r,t.y),d;
        double h=min(.026,.11*dbl(t.r-a()));
        if(v.pos()){
            B delta=-f.T/v;
            if(lt(delta,two(code==364?-75:code==394?-56:-37))){
                if(code>=424)return lowCorner(t);
                if(code==330){
                    auto c=corner(t,0);
                    require(lt(-f.T,c.s)&&lt(mag(c.gamma),B(1)/20)&&lt(c.exponent,num(".86")),"330");
                    return c;
                }
                return corner(t,code>=334?1:-1);
            }
            h=min(h,.105*dbl(delta));
        }
        arb_set_d(d.v,h);pointStep(t,d,n,code>=330?-1:0);
    }
    throw runtime_error("collision steps");
}
void sample(int code,Point x){
    int label=code; B p=-code*sqr(pi())/(code>999?1000000000:10000);if(code>999)code=317;x.push_back(p);
    auto y=inclusion(x,3,code>=604?93:78);
    auto f=field(0,{y[0],p,rootQ(y[0],p,1)},1);
    auto g=field(a(),{y[1],y[2],rootQ(y[1],y[2],2)},2);
    auto c=shot(y,code,code==364?52:code==394?48:39);
    cout<<"row "<<label<<" "<<decimal(y[0]/sqr(pi()),21)<<" "<<decimal(f.Q/f.k,10)<<" "<<decimal(g.Q/g.k,10)
      <<" "<<decimal(c.rc,code==364?21:code==317?10:8)<<" "<<decimal(c.exponent,code==364?21:code==317?10:8)<<" "<<steps<<endl;
}
int main(int argc,char** argv){
 try{
    require(argc==3,"bits and group");
    flint_set_num_threads(1); bits=stoi(argv[1]);
    require(bits==256||bits==512,"precision");
    int group=stoi(argv[2]);
    cout<<"map "<<bits<<" "<<group<<endl;
    ifstream f("data.txt");int k;string h,H,p;
    int count=0;
    while(f>>k>>h>>H>>p){
        if((count++%2)!=group)continue;
        steps=0;
        Point x={num(h.c_str()),num(H.c_str()),num(p.c_str())};
        sample(k,x);
    }
    require(count==18,"inventory");
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
