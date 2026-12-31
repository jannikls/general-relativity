#include "integrate.hpp"
#include "../emit.hpp"
struct Row{int l,h;bool rev;};
Part integrate(Row row,int ref){
 bool r=row.rev;A xi=hull(q(row.l,1000),q(row.h,1000));
 Part out;bool second=r&&row.l>=100;
 vector<pair<A,A>> x,y;
 auto add=[](vector<pair<A,A>>&v,int a,int b,int step){
  for(int j=a;j<b;j+=step)v.emplace_back(hull(q(j,1000),q(min(j+step,b),1000)),q(min(j+step,b)-j,1000));
 };
 if(r){
  add(x,second?5:100,200,25/ref);add(x,200,2000,25/ref);add(x,2000,4000,100/ref);add(x,4000,12000,500/ref);
  if(second){add(y,-4000,-1000,100/ref);add(y,-1000,1000,40/ref);add(y,1000,4000,100/ref);}else{ 
  add(y,-60000,-12000,2000/ref);add(y,-12000,-5000,500/ref);add(y,-5000,5000,200/ref);add(y,5000,12000,500/ref);add(y,12000,60000,2000/ref);
  }
 }else{
  add(x,20,500,40/ref);add(x,500,6000,50/ref);add(x,6000,8200,100/ref);add(x,8200,11000,200/ref);add(x,11000,24000,500/ref);
  add(y,-4000,-2000,200/ref);add(y,-2000,-1000,100/ref);add(y,-1000,1000,40/ref);add(y,1000,2000,100/ref);add(y,2000,4000,200/ref);
 }
 int index=0;
 for(auto&[u,du]:x){
  A g=r?xi*sqrt(u):sqrt(u),p=r?sq(g):u,b=r?u:p*xi;
  for(auto&[v,dv]:y){
   A k=r&&!second?sq(b)-g*v:v-sq(p)/4,t=r&&!second?k+sq(p)/4:v;
   if(4<ab(t))continue;
   A d=r&&!second?v:(sq(b)-k)/g;
   if(r&&60<ab(d))continue;
   Part amt=calc(p,cut(t,-4,4),b,g,d,k,r?-1:index++);
   if(r&&((!second&&!(ab(t)<4))||(second&&!(ab(d)<60))))amt.gain=0;
   A factor=(r?sq(u):p*g)/(2*sq(pi()))*du*dv/(second?g:A(1));
   out.add(amt,factor);
  }
 }
 // m-lattice rounding, density conversion and d factors.
 A h=r&&!second?q(4,10000):q(2,1000000);
 out.gain=low(out.gain*(1-h));
 for(A*z:{&out.loss,&out.other,&out.far})*z=up(*z*(1+h));
 return out;
}
int main(int argc,char**argv){
 init(argc,argv);readall();
 int ref=argc>3?atoi(argv[3]):1,only=argc>4?atoi(argv[4]):-1,sh=argc>5?atoi(argv[5]):0,nsh=argc>6?atoi(argv[6]):1,rlo=argc>7?atoi(argv[7]):0,rhi=argc>8?atoi(argv[8]):100000;
 setbuf(stdout,nullptr);printf("SPINx2 %d ref %d ranks %d %d shard %d/%d\n",JJ,ref,MR,RR,sh,nsh);
 vector<Row> rows;
 auto add=[&](int a,int b,int n,bool r){for(int i=a;i<b;i+=n)rows.push_back({i,min(i+n,b),r});};
 add(0,200,20,0);add(200,1000,50,0);add(1000,3600,100,0);
 add(0,100,10,1);add(100,530,20,1);
 {vector<Row> z;int c=0;for(auto&r:rows)if((only<0||r.rev==only)&&r.l>=rlo&&r.l<rhi&&c++%nsh==sh)z.push_back(r);rows=z;}
 vector<Part> vals(rows.size());
 parallel(rows.size(),[&](int i){
   vals[i]=integrate(rows[i],ref);
   static mutex mu;lock_guard<mutex> lk(mu);
   A v=low(vals[i].sum());check(arb_is_finite(v.a),"integral");
   printf("row14 %d %d %d %ld\n",int(rows[i].rev),rows[i].l,rows[i].h,down14(v));
   printf("row %d %d %d ",rows[i].rev,rows[i].l,rows[i].h);
   for(A a:{low(vals[i].gain),up(vals[i].loss),up(vals[i].other),up(vals[i].far),v}){a.print(13);printf(" ");}puts("");
 });
 printf("rows done %zu\n",rows.size());
}
