#include "interval.h"
using Box=array<I,5>;
long long visits=0;
bool folds=false;
bool test(Box box,bool debug=false){
 auto [d,q,v,b,p]=box;
 if(d.l>0)q.clip(p*v/d);
 if(q.empty())return true;
 I a=sq(d)*q,z=1-2*d+a;
 if(z.h<0)return true;
 z=pos(z);

 if(v.l>0)p.clip(d*q/v);
 else if(v.h>0)p.clip((d*q/v.h).l,1);
 if(p.empty())return true;
 I l=(1-b)/(1-p),s=2*b+l;
 s.clip(1,2);
 if(folds&&sq(l*p).h<.0133)return true;
 I den=4*b*z+l*(z+2-2*d),H,w;
 if(den.l>1e-12){H=2*sq(l)/den;w=2*z/den;}
 else{H={0,6};w={0,.67};}
 H.clip(0,(2*l/(z+2-2*d)).h);
 I den2=4*b+l*(1+2/(1-d));den2.clip(3,100);w.clip(0,(2/den2).h);
 if(H.empty()||w.empty())return true;
 I X=1-w*s/2;X.clip(.5,1);
 I D=H*d,J=D+3*s*X,Y=H+2*b*X-w*sq(b),C=Y*s/2+X*b*(b+l);
 I e=1-w;
 if(e.l<=0||J.l<=0||C.l<-.5)return false;
 I W=d*v+2*d*(1-d*q)+p*z;
 I R=(1-2*p)*W+2*(1-p)*(d*(1-d*q)+p*z);
 I B=1+C+l*H*p*R/(4*e);
 I S=H*(1-p)*W-sq(H*R)/(16*e);
 if(S.h<0)return true;
 S=pos(S);
 if(B.l<=0)return false;
 I T=2*S/(B+root(sq(B)+sq(l*p)*S/e));
 T.clip(0,1);if(T.empty())return true;
 I N=pos(1-T);
 I delta=sq(l*p)*T;
 I A=w*(1-delta),Q=Y*b*(b+l)/(1-delta);
 I h=A/J,g=Q/J;g.clip(0,.5);if(g.empty())return true;
 I t=pos(4*h*g);if(t.h>.875)return false;
 I hp=lookup(t,0),hpp=lookup(t,1);
 I dt=4*h*(1-2*g),dtt=8*h*(3*g-2);
 I f=D/J,L=f*(-.5+dt*hp);
 I M=sq(f)*(.5+dtt*hp+sq(dt)*hpp);
 I Z=sq(v),j=sq(d*v)+(1-a)*(2*d*v+(1-a)*N),k=2*z*d*T;
 I u=Z*(1+d*(4*d-2)-3*a)+2*v*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q))));
 u=pos(u);
 I B0=(3*j*q-Z)/2;
 auto [y,dy,ddy]=radial(q);
 I F=B0/2+Z*L+u*y;
 if(folds){
   if(F.l>0||delta.h<.0133)return true;
   // q=p*v/d so Fscaled/v >= v*(L-.25) + p/d*(.75*j+.1875*u)
   if(d.h>0&&(v*(L-.25)+p/d.h*(.75*j+.1875*u)).l>0)return true;
   return false;
 }
 if(F.h<0)return true;
 I U=j*(j*(16+q*(13.5*q-30))+(1.5*q-8)*u+Z*(4-3*q))+(16-12*q)*k*Z+u*(1.5*Z-u)-.5*sq(Z);
 I bp=1.5*(j*((4-6*q)*j-2*u+2*Z)+4*k*Z);
 I Lp=(B0*L+Z*M)*Z;
 I Fp=q*bp/2+Lp+U*y+sq(u)*dy;
 if(Fp.h<0)return true;
 // F>=0 => Z*(.25-L) <= q*.75*j+u*y
 I K=(B0*L+Z*M);
 if(L.h<.25){
    K=pos(K)/(.25-L);
    I cq=bp/2+.75*j*K,cy=U+sq(u)*y+u*K;
    if(cy.h<0&&(cq+cy*lookup(I(min(.875,max(0.,(1-q).l))),0)).h<0)return true;
 }
 if(debug){SHOW(F);SHOW(Fp);SHOW(j);SHOW(u);SHOW(L);SHOW(U);SHOW(T);puts("");}
 return false;
}
int deep=0;
void run(Box box,int depth=0){
 ++visits;if(visits%2000000==0){printf("%lld",visits);for(auto x:box)SHOW(x);puts("");fflush(stdout);}
 if(test(box))return;
 if(depth>deep){deep=depth;if(depth>45){printf("%lld %d",visits,depth);for(auto x:box)SHOW(x);puts("");test(box,true);fflush(stdout);}}
 if(depth>=70){exit(1);}
 double best=-1;int k=0;
 double weights[]={1.5,1,1,.6,3};
 for(int i=0;i<5;i++){double a=box[i].width()*weights[i];if(a>best){best=a;k=i;}}
 Box t=box;t[k].h=box[k].l=box[k].mid();
 run(t,depth+1);run(box,depth+1);
}
int main(int argc,char** argv){
 readtab();
 run({I(0,.7265625),I(0,1),I(0,1),I(0,1),I(0,.1328125)});
 printf("tail %lld depth %d\n",visits,deep);
 folds=true;visits=0;deep=0;
 run({I(0,.7265625),I(0,1),I(0,1),I(0,1),I(0,.1328125)});
 printf("done %lld depth %d\n",visits,deep);
}
