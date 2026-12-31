#include "balls.hpp"
#include <fstream>
#include <map>
using Bands=map<int,pair<B,B>>;
B angular_cap(int l,B c){
 B eta=2*l+1,v=4*c+sqr(c);
 return (sqr(eta)+sqr(v))*(PI()/(2*eta)+(sqrt(l*(l+1)+4*c+eta+B(1)/4)+B(1)/2)/sqr(eta));
}
long cells;
B part(Kerr& k,int l,int m,int sign,B left,B right,int mesh){
 // x=|p|/kappa. No straddling a cusp.
 B a=k.a,d=k.d,H=k.h,pi=PI();
 int n=max(1,int(ceil(mesh*(right-left).guess())));
 B dx=(right-left)/n,sum;
 require(right>left);
 for(int j=0;j<n;j++){
  B x=left+j*dx,y=x+dx,lo=m*k.u+sign*H*(sign==1?x:y),hi=lo+dx*H;
  B thermal=x>0?x/expm1(2*pi*x):1/(2*pi);
  B b2=sqr(l+B(1)/2)-8-4*a*hi-(15+sqr(a))*sqr(hi)/2;
  if(b2>B(25)/4&&4*sqrt(b2)>hi*d){
   B b=sqrt(b2),ratio=sqrt(1-4/b2)*(b-B(3)/2)*(b-B(1)/2)/((b+B(3)/2)*(b+B(1)/2));
   B M=ratio*exp(pi*(2*lo-a*m)/d-hi*d+2*b*(log(4*b/(hi*d))-1));
   B t=1/(1+M),ds=x>0?x/sinh(pi*x):1/pi;
   thermal=small(thermal,y*coth(pi*y)*t+ds*sqrt(t));
  }
  sum=sum+thermal*angular_cap(l,a*hi);
 }
 cells+=n;
 return k.f*sqr(H)*dx*sum;
}
B far(Kerr&k,int l,B W){
 B speed=2*PI()/k.h-5/W;require(speed>0&&W-2*k.u>k.h);
 return k.f*800*W*powi(l+W,4)*exp(-2*PI()*(W-2*k.u)/k.h)/speed;
}
B infinite(Kerr&k){
 int L=101;
 B b=exp(k.d/8+B(3)/5*(1+log(5*k.d/48)));
 B factor=2*PI()*k.a/k.d; // exponent in inverse M, before square root
 B cost=k.f*2*300*powi(B(L),5)/4*2*k.h/PI()*sqrt(B(10))*exp(factor/2)*powi(b,L);
 B ratio=powi(B(L+1)/L,5);
 B r=b*ratio,s=exp(-PI()/(2*k.h))*ratio;
 require(r<1&&s<1);
 return cost/(1-r)+far(k,L,B(L)/4)/(1-s);
}
void solve(int spin,Bands bands){
 Kerr k(spin);cells=0;
 B top=2*k.u+16*k.h,all=infinite(k),out,raw=all;
 int last=bands.rbegin()->first;
 cout<<"INFINITE "<<spin<<" "<<all.str(9)<<endl;
 for(int l=100;l>=2;l--){
  B x=(2*k.u-2*k.o)/k.h,neg=2*k.u/k.h,stop=(top+2*k.u)/k.h;
  int mesh=l<=10?160:(l<=24?38:7);
  B common=far(k,l,top)+part(k,l,-2,1,neg,stop,mesh);
  auto positive=[&](B x1,B x2){return part(k,l,2,-1,x1,x,mesh)+part(k,l,2,1,x2,16,mesh);};
  if(l>=8){
   B val=common+positive(0,0);
   raw=raw+val;
   if(l>last)all=all+val;
   if(l<=12||l==16||l==20||l==22||l==25)cout<<"RAW "<<spin<<" "<<l<<" "<<raw.str(12)<<endl;
  }
  if(l<=last){
   auto [u,v]=bands.at(l);
   require(u<2*k.u&&v>2*k.u);
   B val=common+positive((2*k.u-u)/k.h,(v-2*k.u)/k.h);
   out=out+val;
   cout<<"OUT "<<spin<<" "<<l<<" "<<val.str(10)<<endl;
  }
 }
 if(last<7){
  for(int l=last+1;l<8;l++){
   int mesh=160;
   all=all+far(k,l,top)+part(k,l,-2,1,2*k.u/k.h,(top+2*k.u)/k.h,mesh)
     +part(k,l,2,-1,0,(2*k.u-2*k.o)/k.h,mesh)+part(k,l,2,1,0,16,mesh);
  }
 }
 cout<<"DEBIT "<<spin<<" "<<last<<" "<<out.str(16)<<" "<<all.str(16)<<" "<<(out+all).str(16)<<" cells "<<cells<<endl;
}
int main(int argc,char**argv){
 require(argc>=2);bits=atoi(argv[1]);
 ifstream in("data/bands.txt");int s,l,u,v,p,n;
 map<int,Bands> sets;
 while(in>>s>>l>>u>>v>>p>>n)sets[s][l]={B(u)/1000,B(v)/1000};
 require(sets.size()==4);
 for(auto &it:sets)if(argc==2||it.first==atoi(argv[2]))solve(it.first,it.second);
}
