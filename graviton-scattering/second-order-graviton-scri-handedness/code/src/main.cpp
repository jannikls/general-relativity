#include "direct.hpp"
#include <sstream>
// Recover the horizon angular map from R_vphi=0 in generator coordinates.
// No Gaunt or twist-source weights are used here.
C second(int n,C x){
 C P=1,Q=x;
 for(int k=2;k<=n;k++){C next=((2*k-1)*x*Q-(k-1)*P)/k;P=Q;Q=next;}
 C p=1-x*x;return (2*x*n*(P-x*Q)/p-n*(n+1)*Q)/p;
}
C damour(C w,int i,int j,int c,C ze,C bo){
 C a=-I()*w,b=-a,hvv=(2*a*a-a/2)*ze,hv=b*bo;
 C rho=hvv/(rat(1,2)-2*a);
 C even=-rho/(4*a),betaDot=hv/4;
 Gauss gl(12);
 C num=gl.integrate(-1,1,[&](C x){
   C p=1-x*x,H=p*second(i,x)*even,db=second(j,x)*betaDot;
   return p*p*second(c,x)*2*H*db;
 });
 C den=gl.integrate(-1,1,[&](C x){C u=(1-x*x)*second(c,x);return u*u;});
 return 4*num/den;
}
struct Case {int f,i,j,c;bool photon=false;};
vector<Case> grid(){
 vector<Case> g;
 for(int f:{5,10,15,20,25,30,35,40,50,80})for(int c:{2,4})g.push_back({f,2,2,c});
 for(int c:{2,4,6})g.push_back({45,3,3,c});
 g.push_back({30,2,3,3});g.push_back({35,2,3,5});
 g.push_back({35,1,1,2,true});g.push_back({35,1,2,3,true});g.push_back({30,1,3,2,true});
 return g;
}
string pairstr(C x,int n=18){return re(x).str(n)+" "+im(x).str(n);}
void run(int id){
 auto [f,i,j,c,ph]=grid().at(id);
 C w=rat(f,100);int sign=c%2?-1:1;
 Mode e{ph?'P':'Z',i,w},o{ph?'P':'B',j,w},p{'B',c,0};
 Scat z=e.certify(),b=o.certify();
 C R=z.R()*conjg(b.R()),T=z.T()*conjg(b.T()),law=sign-R,H=sign*T;
 Source src(e,o,p);C K=src.K(w);
 C normE=norm2(z.T())+norm2(z.R())-1,normB=norm2(b.T())+norm2(b.R())-1;
 C phase=0,trans=0,hor=0,flip=0;
 if(!ph){
   C B=damour(w,i,j,c,z.T(),conjg(b.T()));hor=2*B/(p.L()*K)-T;
   check(hor.includes0()&&hor.rad()<1e-20,"horizon");
 }
 if(i==j){
   C x=ph?C(0):12*w/(e.L()*(e.L()-2));
   C q=(1+I()*x)/(1-I()*x);phase=z.R()-q*b.R();trans=z.T()-b.T();
   check(phase.includes0()&&trans.includes0()&&phase.rad()<1e-20&&trans.rad()<1e-20,"phase/T");
   C t=norm2(b.T()),r=norm2(b.R()),Vc=t+2*r*x*x/(1+x*x),Uc=2*r*x/(1+x*x);
   check((law-Vc+I()*Uc).includes0(),"Stokes");
   flip=Vc/t;
   if(!ph && i==2 && f==10)check(C(1633)<flip&&flip<C(1634),"enhancement");
   if(!ph && i==2 && f==30)check(rat(27732,100000)<Uc&&Uc<rat(27733,100000),"interference");
 }
 if(ph && i!=j)check(C(1)<magC(law-H),"mixed photon");
 if(ph && i==j)check((law-H).includes0(),"same photon");
 cout<<"CASE "<<id<<" "<<(ph?"EM":"GR")<<" "<<f<<" "<<i<<" "<<j<<" "<<c<<"\n";
 cout<<"BALL T2="<<norm2(b.T()).ball(38)<<" V="<<re(law).ball(38)<<" U="<<(-im(law)).ball(38)<<" enhancement="<<flip.ball(32)<<"\n";
 cout<<"CERT "<<pairstr(z.R(),30)<<" "<<pairstr(b.R(),30)<<" "<<pairstr(z.T(),30)<<" "<<pairstr(b.T(),30)<<"\n";
 cout<<"RAD "<<normE.rad()<<" "<<normB.rad()<<" "<<phase.rad()<<" "<<trans.rad()<<" "<<hor.rad()<<" "<<law.rad()<<"\n";
 cout<<"TARGET "<<pairstr(law,22)<<" "<<pairstr(H,22)<<" "<<pairstr(K,22)<<"\n";
 C raw[3];
 long scale=1000000;
 for(int k=0;k<3;k++,scale*=10){
   auto v=direct(w,rat(1,scale),i,j,c,ph);raw[k]=v.S/K;
   check(raw[k].rad()<1e-16,"quadrature arithmetic");
   cout<<"RAW "<<scale<<" "<<pairstr(v.S)<<" "<<pairstr(raw[k])<<" "<<pairstr(v.inner/K,11)<<" "<<pairstr(v.fast/K,11)<<" "<<pairstr(v.slow/K,11)<<" "<<pairstr(v.tail/K,11)<<" "<<raw[k].rad()<<"\n";
 }
 C lim=(raw[0]-20*raw[1]+100*raw[2])/81;
 C shift=(raw[0]-11*raw[1]+10*raw[2])*1000000*10/(9*logC(10));
 C err=magC(lim-law);
 cout<<"LIMIT "<<pairstr(lim)<<" "<<err.str(8)<<" "<<pairstr(shift,10)<<" "<<pairstr(K*lim)<<"\n";
 check(err<rat(1,10000000),"direct versus law "+err.ball(7));
 cout<<"PASS "<<id<<endl;
}
int main(int argc,char**argv){
 try{
   if(argc==1){cout<<grid().size()<<endl;return 0;}
   check(argc==3,"bits and id required");prec=stoi(argv[1]);check(prec==256||prec==512,"precision");
   int id=stoi(argv[2]);cout<<"ARB "<<prec<<" FLINT "<<flint_version<<"\n";run(id);
   flint_cleanup_master();return 0;
 }catch(const exception& e){cerr<<"FAIL "<<e.what()<<endl;flint_cleanup_master();return 1;}
}
