#include "model.hpp"
void test(){
 B h=299*sqr(pi())/10000,p=-364*sqr(pi())/10000;
 int n=bits==256?79:88;
 auto t=germ(h,p,1,1,n);
 auto o=field(0,{h,p,rootQ(h,p,1)},1);
 cout<<"origin "<<decimal(rootQ(h,p,1),24)<<" "<<decimal(o.Q/o.k,24)<<endl;
 to(t,a()-two(bits==256?-69:-92),n,-1,.10,.006);
 End e=terminal(t);
 require(lt(num("9.45995"),e.A)&&lt(e.A,num("9.45997")),"A");
 cout<<"center "<<decimal(e.A,bits==256?16:21)<<" "<<decimal(e.lam,bits==256?17:22)
    <<" "<<decimal(e.y[0],30)<<" "<<decimal(e.y[1],30)<<endl;
 auto right=germ(e.y[0],e.y[1],2,1,n);
 to(right,num("2.64"),n,-1,.1,.003);
 B left=field(right.r,right.y).S;
 to(right,num("2.65"),n,0,.1,.0005);
 B plus=field(right.r,right.y).S;
 require(lt(left,0)&&plus.pos(),"sign");
 cout<<"S "<<decimal(left,23)<<" "<<decimal(plus,23)<<endl;
 auto c=approach(right,n,-1,two(-69));
 require(lt(c.exponent,1),"beta");
 cout<<"DSZ "<<decimal(c.rc,21)<<" "<<decimal(c.exponent,21)<<" "<<decimal(1-c.exponent,21)<<endl;
 cout<<"center_steps "<<steps<<endl;
}
int main(int argc,char** argv){
 try{
 require(argc==2,"bits");
 flint_set_num_threads(1); bits=stoi(argv[1]);
 require(bits==256||bits==512,"precision");
 cout<<"precision "<<bits<<endl;
 test();steps=0;tableBox(7,19);cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
