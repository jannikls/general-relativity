#include "odd_solver.hpp"
void run(int id){
 int f=array<int,3>{20,35,50}.at(id/2);char mode=id%2?'B':'Z';
 C w=rat(f,100);Scat s=Mode{mode,2,w}.certify();
 C T=norm2(s.T()),R=norm2(s.R());
 // The signed 108/25 coefficient is obtained separately in horizon.py.
 C B=108*w*T/25,expect=-2*B/12;
 C target=-18*w*(1-R)/25;
 check((target-expect).includes0(),"odd antipode");
 cout<<"ODD "<<id<<" "<<mode<<" "<<f<<" "<<T.ball(36)<<"\n";
 cout<<"TARGET "<<expect.ball(32)<<" B="<<B.ball(32)<<"\n";
 C raw[3];long scale=1000000;
 for(int k=0;k<3;k++,scale*=10){
    Result d=odd_direct(w,rat(1,scale),mode);raw[k]=d.S;
    check(raw[k].rad()<1e-14,"odd arithmetic");
    cout<<"RAW "<<scale<<" "<<re(d.S).str(20)<<" "<<im(d.S).str(20)<<" "<<raw[k].rad()<<"\n";
 }
 C lim=(raw[0]-20*raw[1]+100*raw[2])/81,err=magC((lim-expect)/w);
 cout<<"LIMIT "<<re(lim).str(20)<<" "<<im(lim).str(20)<<" "<<err.str(8)<<" "<<re(lim/(w*T)).str(15)<<"\n";
 check(err<rat(1,10000000),"odd direct");
 cout<<"PASS "<<id<<endl;
}
int main(int argc,char**argv){
 try{
   if(argc==1){cout<<6<<endl;return 0;}
   check(argc==3,"bits and id required");prec=stoi(argv[1]);check(prec==256||prec==512,"precision");
   int id=stoi(argv[2]);cout<<"ARB "<<prec<<" FLINT "<<flint_version<<"\n";run(id);
   flint_cleanup_master();return 0;
 }catch(const exception& e){cerr<<"FAIL "<<e.what()<<endl;flint_cleanup_master();return 1;}
}
