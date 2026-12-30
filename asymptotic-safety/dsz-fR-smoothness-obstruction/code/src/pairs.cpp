#include "gs.hpp"
#include <fstream>
void pairtest(Point x,int code,int k){
    auto l=systemAt(x,3,83,true);
    auto C=inverse(l.D);
    B b=two(-187),bound;
    for(int i=0;i<3;i++){
        B test=mag(dp(C[i],l.f)/b);
        for(int j=0;j<3;j++){
            B v=-(i==j);
            for(int j0=0;j0<3;j0++)addmul(v,C[i][j0],l.D[j0][j]);
            test=test+mag(v);
        }
        bound=maxb(bound,test);
    }
    require(lt(bound,B(1)/2),"image "+show(bound));
    Map g(0,x);
    B d=two(-149);
    auto A=g.run(0,d,83,true),Z=g.run(0,-d,83,true);
    Point y(3);for(int i=0;i<3;i++)y[i]=err((Z[i]-A[i])/(2*d),two(-10)*(2*two(88)*two(-122)+16*two(176)*b));
    Point tangent(3);B size;
    for(int i=0;i<3;i++){tangent[i]=dp(C[i],y);size=maxb(size,mag(tangent[i]));}
    B slope=err(tangent[0],bound*size/(1-bound));
    require(lt(0,(k%2?-1:1)*slope),"derivative "+show(slope));
    for(int i=0;i<3;i++)x[i]=err(x[i],b);
    B q=rootQ(x[0],x[3],1);
    auto f=field(0,{x[0],x[3],q},1);
    B Q=rootQ(x[1],x[2],2);
    auto z=field(a(),{x[1],x[2],Q},2);
    State t=germ(x[1],x[2],2,1,44);
    auto c=approach(t,43,0,two(-41));
    require(lt(1,c.exponent)&&lt(c.s,0),"upper");
    cout<<"pair "<<code<<" "<<decimal(x[0]/sqr(pi()),21)<<" "<<decimal(f.Q/f.k,10)<<" "<<decimal(z.Q/z.k,10)
        <<" "<<decimal(c.rc,9)<<" "<<decimal(c.exponent,9)<<" derivative "<<(k%2?"negative":"positive")<<endl;
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");
    flint_set_num_threads(1); bits=stoi(argv[1]);require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;
    ifstream f("pairs.txt");int k;string h,H,p;
    int count=0;
    while(f>>k>>h>>H>>p){
        Point x={num(h.c_str()),num(H.c_str()),num(p.c_str()),-k*sqr(pi())/1000000};
        pairtest(x,k,count++);
    }
    require(count==4,"inventory");
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
