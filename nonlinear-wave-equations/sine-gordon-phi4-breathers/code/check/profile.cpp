// Integrate the field, its radial velocity and its square in the scaled
// step variable. Secants use only the Robin functional, no variation tube.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
using R=mpf_class;
int order,mesh;
struct Shot{
 R t=0,y,v=0;
 int nodes=0;
 Shot(R a):y(a){}
 R robin(){return (1+t)*y+t*v;}
 void advance(int end,int sign){
  std::vector<R> f(order+1),g(f),sq(f),force(f);
  while(t<end && abs(y)<R("1e45")){
   R h=R(1)/(mesh*(1+abs(y)+sqrt(abs(v))));
   if(t>0 && h*3>t)h=t/3;
   if(t+h>end)h=end-t;
   R q=0;
   if(t>0) q=h/t;
   f[0]=y; g[0]=v;
   R yy=y,vv=v;
   for(int j=0;j<order;j++){
    sq[j]=0;force[j]=0;
    for(int i=0;i<=j;i++)sq[j]+=f[i]*f[j-i];
    for(int i=0;i<=j;i++)force[j]+=sq[i]*f[j-i];
    force[j]=sign*(f[j]-force[j]);
    f[j+1]=h*g[j]/(j+1);
    if(t==0)g[j+1]=h*force[j]/(j+3);
    else {
     R a=h*force[j]-q*(j+2)*g[j];
     if(j)a+=q*h*force[j-1];
     g[j+1]=a/(j+1);
    }
    yy+=f[j+1];vv+=g[j+1];
   }
   if(yy*y<0)nodes++;
   y=yy;v=vv;t+=h;
  }
 }
};
R functional(R a,int radius){
 Shot s(a);s.advance(radius,1);return s.robin();
}
int main(int argc,char**argv){
 int kind=atoi(argv[1]);
 mpf_set_default_prec(kind==1?640:832);
 std::cout<<std::setprecision(125);
 R a("29.12"),b("29.14");
 for(int r:{8,16,30,54,67}){
  order=r<16?55:r<30?88:kind==1?152:168;
  mesh=r<16?6:kind==1?7:8;
  if(r>8)b=a+(r==16?R("1e-14"):r==30?R("1e-26"):r==54?R("1e-49"):R("1e-91"));
  R A=functional(a,r),B=functional(b,r);
  int it=r==8?7:r<=30?3:2;
  for(int j=0;j<it && B!=A;j++){
    R next=b-B*(b-a)/(B-A);
    a=b;b=next;A=B;B=functional(b,r);
  }
  a=b;
  std::cout<<"match "<<r<<" "<<a<<" "<<B<<std::endl;
 }
 Shot s(a);s.advance(18,1);
 R delta("1e-48");
 Shot l(a-delta),h(a+delta);l.advance(18,1);h.advance(18,1);
 std::cout<<"core "<<s.nodes<<" "<<18*s.y<<" "<<s.y+18*s.v<<" "<<18*(h.y-l.y)/(2*delta)<<" "<<(h.y-l.y+18*(h.v-l.v))/(2*delta)<<std::endl;
 s.advance(48,1);
 std::cout<<"far "<<s.nodes<<" "<<48*s.y<<" "<<s.robin()<<std::endl;
 for(int i:{-1,1}){
   Shot e(a+i*R("5e-77"));e.advance(48,1);
   std::cout<<"perturb "<<i<<" "<<e.robin()<<std::endl;
 }
 Shot im(a);im.advance(1,-1);
 std::cout<<"singular "<<im.t<<" "<<im.y<<" "<<im.t+sqrt(R(2))/im.y<<std::endl;
}
