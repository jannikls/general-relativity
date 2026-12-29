#include "interval.h"
using Box=array<I,4>;
long long visits=0;
bool test(Box box,int mode){
 auto [d,q,p,b]=box;
 I a=sq(d)*q,z=1-2*d+a;
 if(z.h<0)return true;
 z=pos(z);
 I f(0,(d/(3-2*d)).h);
 if(mode==1){
   I l=(1-b)/(1-p),s=2*b+l;
   s.clip(1,2);
   I den=4*b*z+l*(z+2-2*d);
   I H(0,20);
   if(den.l>1e-10)H=2*sq(l)/den;
   H.clip(0,(2*l/(z+2-2*d)).h);
   I W=a+2*p*(d-a)+sq(p)*z;
   I R=(1-2*p)*W+2*p*(1-p)*(d-a+p*z);
   if((16*p*(1-p)*W-H*sq(R)).h<0)return true;
   I SX=s*(2*b*z+2*l*(1-d));
   if(SX.l>0&&l.l>0)f.clip(0,(1/(1+3*SX/(2*d*sq(l)))).h);
   else f.clip(0,(H*d/(H*d+1.5)).h);
   assert(!f.empty());
 }
 I F=(3*(a+2*p*(1-a))-1)/4-f/2;
 if(F.l>0)return true;
 I c0=1+d*(4*d-2)-3*a,c1=1+q*d*(-3+d*(3-4*d+3*d*q)),c2=4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q)));
 if(c2.l<0)return false;
 Rad r=radial(q);
 I u=c0;
 if(c1.l>=0){
    I h=lookup(I(min(.875, max(0.,(1-q).l))),0);
    if((F+c0*r.y+2*p*c1*h/(d.h)).l>0)return true;
 }
 if(q.l>0&&d.l>0){
    u=u+2*p*c1/(q*d);
    if((F+pos(u)*r.y).l>0)return true;
 }
 return false;
}
void run(Box box,int mode,int depth=0){
 ++visits;
 if(test(box,mode))return;
 if(depth>60){for(auto x:box)SHOW(x);puts("");exit(1);}
 double best=-1;int k=0;
 double weights[]={2,1,2.5,.4};
 for(int i=0;i<4;i++){double a=box[i].width()*weights[i];if(a>best){best=a;k=i;}}
 Box t=box;t[k].h=box[k].l=box[k].mid();
 run(t,mode,depth+1);run(box,mode,depth+1);
}
int main(){
 readtab();
 run({I(0,.7265625),I(0,1),I(.1328125,.25),I(0)},0);
 printf("p %lld\n",visits);
 run({I(.7265625,.90625),I(0,1),I(0,.25),I(0,1)},1);
 printf("d %lld\n",visits);
}
