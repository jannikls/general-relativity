#include "ball.hpp"
namespace low{
constexpr int M=60,N=43,K=22;
constexpr auto allowance="1e-14";
#include "path.hpp"
}
constexpr int M=124,N=76,K=40;
constexpr auto allowance="1e-36";
#include "path.hpp"
V product(const V&x,const V&y){
 V a(x.size()+y.size()-1);
 for(int i=0;i<int(x.size());i++)for(int j=0;j<int(y.size());j++)
   arb_addmul(a[i+j].x,x[i].x,y[j].x,bits);
 return a;
}
B value(const V&x,B w){B a;for(int i=int(x.size())-1;i>=0;i--)a=x[i]+a*w;return a;}
pair<B,B> charges(const V&x,B a,B rad0,bool cert){
 State s(x,a);V F=s.F,H=s.H,Hp(M);B z=wide(s.z,rad0),err=rad0+B("1e-36");
 for(int i=1;i<=M;i++)Hp[i-1]=i*H[i];
 B w("0.78");
 for(int j=0;j<8;j++)w=mid(w-value(H,w)/value(Hp,w));
 B pad=err*10;
 if(cert)need(w>0&&w<B("0.90")&&value(H,w-pad)>err&&value(H,w+pad)<-err,"axis");
 w=wide(w,pad);B r=sqrt(w*t),k=-2*r/t*wide(value(Hp,w),err);
 B hh=wide(s.v[1],rad0)/t;
 B E2=a*((48+32*a*wide(s.v[0],rad0)-3*z)*wide(s.v[0],rad0)+12*hh-2*a*sq(hh))/3;
 B Q=sqrt(E2)*sin(2*r)/k;
 auto integ=[&](V y){
    B res;
    for(int i=int(y.size())-1;i>=0;i--)res=res*w+y[i]/(2*i+1);
    return res*r;
 };
 V hp2=product(Hp,Hp);hp2.insert(hp2.begin(),0);
 if(cert)need(k>0&&sum(Hp)<100&&sum(H)<100&&sum(F)<3,"integrals");
 B grav=2*z*integ(product(H,product(F,F)))+rat(16,3)*(2*integ(H)-8*integ(product(H,H)))+rat(80,3)/t*integ(hp2);
 B J=(wide(grav,err*30000)+E2*(r-sin(4*r)/4))/sq(k);
 B M2=(sq(Q)+sqrt(sq(sq(Q))+4*sq(J)))/2;
 if(cert)cout<<"AXIS "<<r.out(37)<<" "<<k.out(37)<<" "<<E2.out(37)<<" "<<Q.out(37)<<" "<<J.out(37)<<endl;
 return {J/M2,sqrt(M2/2)};
}
int main(int argc,char**argv){
 try{
 bits=stoi(argv[1]);flint_set_num_threads(1);setup();
 target=B("0.161205287117379896055260720166605950764681375");
 B a("0.492594702921487117533264442325377975164330156");
 low::target=target;low::setup();
 V x(low::D); x=low::polish(x,0,2);
 int n=160;
 cout<<"MAXWELL "<<bits<<" "<<n<<" "<<a.out(45)<<" "<<target.out(45)<<endl;
 for(int i=0;i<n;i++){
   B d=a/(2*n),c=(2*i+1)*d;
   V m=low::polish(x,c,2),r=low::polish(m,c+d,2);
   low::Path path(r,m,x,c,d);
   low::verify(path,i,B("3e-4"));
   x=r;
 }
 V lifted(D);lifted[0]=x[0];
 for(int i=1;i<=low::M;i++){
  if(i<low::M)lifted[i]=x[i];
  lifted[M-1+i]=x[low::M-1+i];
 }
 V y=polish(lifted,a,5);
 B distance;
 for(int i=0;i<D;i++)distance=distance+magb(y[i]-lifted[i]);
 B radius("1e-32");
 need(distance+radius<B("3e-4"),"refined endpoint");
 Path origin(y,y,y,a,0);verify(origin,-1,radius);
 auto [s,m]=charges(y,a,radius,true);
 cout<<"LABELS "<<s.out(38)<<" "<<m.out(38)<<endl;
 need(magb(s-B("0.01951969366738631914475483742"))<B("1e-26")&&magb(m-B("1.03370800916977391019490579"))<B("1e-26"),"physical labels");
 cout<<"DONE"<<endl;
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 flint_cleanup();return 0;
}
