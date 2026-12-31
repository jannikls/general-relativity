// Supplementary mixed check. Uses the package's calc as a cell oracle only.
// Alternate equal subdivisions and analytic integrals of the weights.
#include "integrate.hpp"
#include "emit.hpp"
using Mesh=vector<pair<A,A>>;
void divide(Mesh& dst,int a,int b,int n){
 auto edge=[&](int i){return q((n-i)*a+i*b,n*1000);};
 for(int j=0;j<n;++j)dst.emplace_back(edge(j),edge(j+1));
}
struct RowTest{int region,left,right;};
A primitive(A z,int chart){return chart==2?sq(z)*z/3:q(2,5)*sq(z)*sqrt(z);}
int main(int argc,char**argv){
 init(argc,argv);readall();setbuf(stdout,nullptr);
 vector<RowTest> plan;
 for(int x=0;x<3600;){int y=x+(x<200?20:(x<1000?50:100));plan.push_back({0,x,y});x=y;}
 for(int x=100;x<530;x+=20)plan.push_back({1,x,min(530,x+20)});
 for(int x=0;x<100;x+=10)plan.push_back({2,x,x+10});
 check(plan.size()==84,"plans");
 parallel(84,[&](int n){
   auto [chart,x0,x1]=plan[n];
   Mesh horizontal,vertical;
   if(chart==0){
     divide(horizontal,20,500,32);divide(horizontal,500,6000,275);
     divide(horizontal,6000,8200,55);divide(horizontal,8200,11000,35);
     divide(horizontal,11000,24000,65);
   }else{
     divide(horizontal,chart==1?5:100,200,chart==1?20:10);
     divide(horizontal,200,2000,180);divide(horizontal,2000,4000,25);divide(horizontal,4000,12000,40);
   }
   if(chart<2){
     divide(vertical,-4000,-1500,50);divide(vertical,-1500,1500,200);divide(vertical,1500,4000,50);
   }else{
     divide(vertical,-60000,-12000,60);divide(vertical,-12000,-5000,35);
     divide(vertical,-5000,5000,128);
     divide(vertical,5000,12000,35);divide(vertical,12000,60000,60);
   }
   A X=hull(q(chart==2?max(1,x0):x0,1000),q(x1,1000)),S=0;
   A fudge=chart==2?q(6,10000):q(2,1000000);
   A base=hull(1-fudge,1+fudge)/(2*sq(pi()));
   if(chart==1)base=base*hull(q(1000,x1),q(1000,x0));
   int cells=0;
   for(auto [l,r]:horizontal){
     A var=hull(l,r),p=chart==0?var:var*sq(X),b=chart==0?var*X:var;
     A root=chart==0?sqrt(var):X*sqrt(var),volume=(primitive(r,chart)-primitive(l,chart))*base;
     for(auto [c,e]:vertical){
       A coord=hull(c,e),tt,delta,energy;
       bool safe=true;
       if(chart==2){
          delta=coord;energy=sq(b)-root*delta;tt=energy+sq(p)/4;
          if(4<ab(tt))continue;
          safe=ab(tt)<4;
       }else{
          tt=coord;energy=tt-sq(p)/4;delta=(sq(b)-energy)/root;
          if(chart==1){if(60<ab(delta))continue;safe=ab(delta)<60;}
       }
       auto cell=calc(p,cut(tt,-4,4),b,root,delta,energy,chart==0?cells:-1);
       A net=(safe?cell.gain:A(0))-(cell.loss+cell.other+cell.far);
       S=S+low(net*volume*(e-c));++cells;
     }
   }
   A charge=chart==0?q(70,1000000):(chart==1?q(1250,1000000):q(2,1000));
   A W=1+sq(q(x0,1000)),floor=low((S-charge)*(chart==0?W*sqrt(W):A(1)));
   static mutex m;lock_guard<mutex> lk(m);
   check(arb_is_finite(floor.a),"finite");
   printf("chart %d L %d R %d cells %d charged14 %ld\n",chart,x0,x1,cells,down14(floor));
 });
}
