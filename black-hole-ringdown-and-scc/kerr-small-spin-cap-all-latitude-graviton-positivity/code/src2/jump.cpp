// Diagnostic only. No inputs from another machine.
#include "integrate.hpp"
#include <map>
#include <fstream>
int main(int argc,char**argv){
 init(argc,argv);readall();
 map<int,map<int,A>> rates0;
 for(int m:{9,10,11,12,14,17,22,31,55}){
  ifstream f("jump/"+to_string(prec)+".farmp."+to_string(m));check(bool(f),"restricted run");
  string line;
  while(getline(f,line))if(line.rfind("R ",0)==0){
   int m0,i,j;char buf[50];A r;
   check(sscanf(line.c_str(),"R %d %d %d %49s",&m0,&i,&j,buf)==4&&m0==m&&i==0,"format");
   check(arb_set_str(r.a,buf,prec)==0&&q(3,10)<r,"positive");
   check(rates0[m].emplace(j,r).second,"unique");
  }
  for(int j=-44;j<44;j++)if(!rates0[m].count(j)){
   A Q=-q(j+1,100)-q(1,1000000),rho=q(1,40);
   check(0<Q&&rho+8*sq(rho)/(m*m*Q)<sq(Q),"omitted");
  }
 }
 A lev[17],edge=0,posEdge=0;long last=LONG_MIN;
 for(int j=0;j<Y;j++){
  A t=hull(tx[j],tx[j+1]),pref=up(therm(tmin(t)));
  for(int i=0;i<X;i++){
   long w=table[(i*Y+j+1)*Zn-1];last=max(last,w);
   edge=hi(edge,-dy(w)*pref);posEdge=hi(posEdge,dy(w)*pref);
  }
 }
 printf("last column max %ld, negative upper ",last);edge.print(14);printf(" positive upper ");posEdge.print(14);puts("");
 for(int k=16;k>=0;k--){
  A M=mval[k],v=hfun(q(43,100)*M,4);
  int m=0;for(auto&r:rates0)if(10*r.first<=upper(10*M)+0 && !(M<r.first))m=r.first;
  for(auto &e:rates0.at(m)){
   int j=e.first,high=max(abs(j),abs(j+1));
   A t=up(q(high,100)*M);
   v=hi(v,(small(A(4),t)+1/(2*pi()))*exp(-e.second*M)*(1+pow(A(10),-6)));
  }
  lev[k]=k==16?v:hi(v,lev[k+1]);
  printf("M ");M.print(6);printf(" threshold %d envelope ",m);lev[k].print(14);puts("");
 }
 A J=2*lev[0]+q(14,100000);
 printf("two envelopes plus .00014 ");J.print(14);puts("");
 check(edge<q(11473,100000000)&&posEdge<q(14,100000),"edge sanity");
}
