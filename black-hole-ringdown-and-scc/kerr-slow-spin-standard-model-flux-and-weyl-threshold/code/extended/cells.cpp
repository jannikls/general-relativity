// Alternate outer integrator. Relies explicitly on the package Packet and its raw grids.
#include "integrate.hpp"
struct Interval {A box,width;};
using Axis=vector<Interval>;
Axis mesh(initializer_list<array<int,3>> ranges,int refine){
 Axis out;
 for(auto v:ranges){
  int step=v[2]/refine;
  for(int l=v[0];l<v[1];l+=step){
   int h=min(l+step,v[1]);
   out.push_back({hull(q(l,1000),q(h,1000)),q(h-l,1000)});
  }
 }
 return out;
}
void solve(int chart,int lo,int hi,int target){
 bool direct=chart==0, delta=chart==1&&lo<100;
 int n=direct?(lo<200?4:lo<1000||JJ==4?2:1):2;
 Axis a=direct?mesh({{20,500,40},{500,6000,50},{6000,8200,100},{8200,11000,200},{11000,24000,500}},n):
               mesh({{5,200,25},{200,2000,25},{2000,4000,100},{4000,12000,500}},n);
 Axis z=delta?mesh({{-60000,-12000,2000},{-12000,-5000,500},{-5000,5000,200},{5000,12000,500},{12000,60000,2000}},n):
        direct?mesh({{-4000,-2000,200},{-2000,-1000,100},{-1000,1000,40},{1000,2000,100},{2000,4000,200}},n):
        mesh({{-4000,-1000,100},{-1000,1000,40},{1000,4000,100}},n);
 A lat=hull(q(lo,1000),q(hi,1000));
 vector<A> lines(z.size());
 parallel(z.size(),[&](int i){
   for(auto const& seg:a){
     A u=seg.box, v=z[i].box;
     A root=direct?sqrt(u):lat*sqrt(u), momentum=direct?u:sq(root);
     A b=direct?lat*u:u;
     A offset=sq(momentum)/4;
     A k=delta?sq(b)-root*v:v-offset;
     A time=delta?k+offset:v;
     if(4<ab(time))continue;
     A disp=delta?v:(sq(b)-k)/root;
     if(!direct&&60<ab(disp))continue;
     auto box=Packet(momentum,cut(time,-4,4),k,root).at(b,disp);
     A jac=direct?momentum*root:delta?sq(b):sq(b)/root;
     A gain=direct||(delta?ab(time)<4:ab(disp)<60)?box.gain:A(0);
     A inner=gain-(box.other+box.loss+box.far);
     lines[i]=lines[i]+low(jac*inner)*seg.width;
   }
 });
 A total=0;
 for(size_t i=0;i<z.size();i++)total=total+lines[i]*z[i].width;
 A net=total/(2*sq(pi()))-A(direct?8805170:15280303)/pow(A(10),12);
 printf("j=%d chart=%d l=%d h=%d target=%d net ",JJ,chart,lo,hi,target);
 net.print(18);puts("");fflush(stdout);
 check(q(target,1000000)<net,"net floor");
}
int main(int argc,char**argv){
 init(argc,argv);readall();
 int c,l,h,g,f,w,u,v;
 while(scanf("%d%d%d%d%d%d%d%d",&c,&l,&h,&g,&f,&w,&u,&v)==8){
   if(c?(l==0||l==100||l==520):(l==0||l==100||l==200||l==350||l==1000||l==1600||l==3500))
     solve(c,l,h,JJ==4?g:JJ==2?f:w);
 }
}
