#include "integrate.hpp"
struct Row{int l,h;bool rev;};
Part integrate(Row row,int ref){
 bool r=row.rev;A xi=hull(q(row.l,1000),q(row.h,1000));
 Part out;bool second=r&&row.l>=100;
 vector<pair<A,A>> x,y;
 auto add=[](vector<pair<A,A>>&v,int a,int b,int step){
  for(int j=a;j<b;j+=step)v.emplace_back(hull(q(j,1000),q(min(j+step,b),1000)),q(min(j+step,b)-j,1000));
 };
 if(r){
  add(x,5,200,25/ref);add(x,200,2000,25/ref);add(x,2000,4000,100/ref);add(x,4000,12000,500/ref);
  if(second){add(y,-4000,-1000,100/ref);add(y,-1000,1000,40/ref);add(y,1000,4000,100/ref);}else{ 
  add(y,-60000,-12000,2000/ref);add(y,-12000,-5000,500/ref);add(y,-5000,5000,200/ref);add(y,5000,12000,500/ref);add(y,12000,60000,2000/ref);
  }
 }else{
  add(x,20,500,40/ref);add(x,500,6000,50/ref);add(x,6000,8200,100/ref);add(x,8200,11000,200/ref);add(x,11000,24000,500/ref);
  add(y,-4000,-2000,200/ref);add(y,-2000,-1000,100/ref);add(y,-1000,1000,40/ref);add(y,1000,2000,100/ref);add(y,2000,4000,200/ref);
 }
 for(auto&[u,du]:x){
  A g=r?xi*sqrt(u):sqrt(u),p=r?sq(g):u,b=r?u:p*xi;
  for(auto&[v,dv]:y){
   A k=r&&!second?sq(b)-g*v:v-sq(p)/4,t=r&&!second?k+sq(p)/4:v;
   if(4<ab(t))continue;
   A d=r&&!second?v:(sq(b)-k)/g;
   if(r&&60<ab(d))continue;
   Part amt=calc(p,cut(t,-4,4),b,g,d,k);
   if(r&&((!second&&!(ab(t)<4))||(second&&!(ab(d)<60))))amt.gain=0;
   A factor=(r?sq(u):p*g)/(2*sq(pi()))*du*dv/(second?g:A(1));
   out.add(amt,factor);
  }
 }
 return out;
}
void emit(Row r,Part a){
 A v=low(a.sum());check(arb_is_finite(v.a),"integral");
 printf("row %d %d %d ",int(r.rev),r.l,r.h);
 for(A x:{low(a.gain),up(a.loss),up(a.other),up(a.far),v}){x.print(21);printf(" ");}puts("");
}
void direct(int l,int h,int step,int ref){
 vector<Row> rows;vector<A> xi;
 for(int i=l;i<h;i+=step){rows.push_back({i,i+step,false});xi.push_back(hull(q(i,1000),q(i+step,1000)));}
 vector<pair<A,A>> x,y;
 auto add=[](vector<pair<A,A>>&v,int a,int b,int step){
  for(int j=a;j<b;j+=step)v.emplace_back(hull(q(j,1000),q(min(j+step,b),1000)),q(min(j+step,b)-j,1000));
 };
 add(x,20,500,40/ref);add(x,500,6000,50/ref);add(x,6000,8200,100/ref);add(x,8200,11000,200/ref);add(x,11000,24000,500/ref);
 add(y,-4000,-2000,200/ref);add(y,-2000,-1000,100/ref);add(y,-1000,1000,40/ref);add(y,1000,2000,100/ref);add(y,2000,4000,200/ref);
 vector<vector<Part>> vals(x.size(),vector<Part>(rows.size()));
 parallel(x.size(),[&](int i){
  auto [p,du]=x[i];A g=sqrt(p);
  for(auto&[t,dv]:y){
   A k=t-sq(p)/4,factor=p*g/(2*sq(pi()))*du*dv;
   Packet packet(p,cut(t,-4,4),k,g);
   for(size_t r=0;r<rows.size();r++){
    A b=p*xi[r],d=(sq(b)-k)/g;
    vals[i][r].add(packet.at(b,d),factor);
   }
  }
 });
 printf("direct %d %d ref %d mesh %zu %zu\n",l,h,ref,x.size(),y.size());
 for(size_t r=0;r<rows.size();r++){
  Part a;for(auto& u:vals)a.add(u[r],1);emit(rows[r],a);
 }
}
int main(int argc,char**argv){
 init(argc,argv);readall();
 setbuf(stdout,nullptr);printf("SPINx2 %d ranks %d %d\n",JJ,MR,RR);
 direct(0,200,20,4);direct(200,1000,50,2);direct(1000,3600,100,JJ==4?2:1);
 vector<Row> rows;
 for(int i=100;i<530;i+=20)rows.push_back({i,min(i+20,530),true});
 for(int i=0;i<100;i+=10)rows.push_back({i,i+10,true});
 vector<Part> vals(rows.size());
 parallel(rows.size(),[&](int i){
  vals[i]=integrate(rows[i],2);
  static mutex mu;lock_guard<mutex> lk(mu);emit(rows[i],vals[i]);
 });
 puts("rows done 84");
}
