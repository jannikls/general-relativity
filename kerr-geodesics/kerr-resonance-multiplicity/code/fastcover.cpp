#include "interval.h"
using Box=array<I,4>;
int mode;
long long visits=0;
#include "affine.h"
bool affine(Box box){
 try{
 A4 d(box[0],0),q(box[1],1),r(box[2],2),b(box[3],3);
 A4 a=sq(d)*q,z=1-2*d+a;
 A4 p=d*q*r;
 A4 l=(1-b)/(1-p),s=2*b+l;
 A4 den=4*b*z+l*(z+2-2*d),H,w;
 H=2*sq(l)/den;w=2*z/den;
 A4 X=1-w*s/2;
 A4 D=H*d,J=D+3*s*X,Y=H+2*b*X-w*sq(b),C=Y*s/2+X*b*(b+l);
 A4 e=1-w;
 A4 W=1+2*r*(1-d*q)+sq(r)*q*z;
 A4 R=(1-2*p)*W+2*r*(1-p)*(1-d*q+r*q*z);
 A4 B=1+C+l*H*a*R/(4*e);
 A4 S=H*d*r*(1-p)*W-sq(D*R)/(16*e);
 A4 T=2*S/(B+root(sq(B)+sq(l*d*q)*S/e));
 A4 N=sq(r)-T;
 A4 delta=sq(l*d*q)*T;
 A4 A=w*(1-delta),Q=Y*b*(b+l)/(1-delta);
 A4 h=A/J,g=Q/J;
 A4 t=4*h*g;
 I t0=t.range();if(t0.h>.875||t0.l<-.05)return false;
 t0.clip(0,.875);if(t0.empty())return true;
 A4 hp(lookup(t0,0)),hpp(lookup(t0,1)),hppp(lookup(t0,2));
 A4 dt=4*h*(1-2*g),dtt=8*h*(3*g-2),dttt=24*h*(3-4*g);
 A4 f=D/J,L=f*(-.5+dt*hp);
 A4 M=sq(f)*(.5+dtt*hp+sq(dt)*hpp);
 A4 O=sq(f)*f*(-1+dttt*hp+3*dt*dtt*hpp+dt*sq(dt)*hppp);
 A4 j=sq(d)+(1-a)*(2*d*r+(1-a)*N),k=2*z*d*T;
 A4 u=1+d*(4*d-2)-3*a+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q))));
 A4 B0=(3*j*q-1)/2;
 auto [yy,yd,ydd]=radial(box[1]); A4 y(yy),dy(yd),ddy(ydd);
 A4 F=B0/2+L+u*y;
 if(F.range().h<0)return true;
 A4 jj=j*((4-6*q)*j-3*u+2)+4*k;
 A4 U=j*(j*(16+q*(13.5*q-30))+(1.5*q-8)*u+4-3*q)+(16-12*q)*k+u*(1.5-u)-.5;
 A4 bp=1.5*q*(j*((4-6*q)*j-2*u+2)+4*k);
 A4 Lp=B0*L+M;
 A4 Fp=bp/2+Lp+U*y+sq(u)*dy;
 if(!Fp.range().zero())return true;
 A4 kp=(-B0-2*u)*k;
 A4 U2=(j*(32+q*(27*q-60))+(1.5*q-8)*u+4-3*q)*jj+(j*((27*q-30)*j+1.5*u-3)-12*k)*q*u+((1.5*q-8)*j-2*u+1.5)*U+(16-12*q)*kp;
 A4 bp2=1.5*q*(u*(jj+j*u)+(2+(8-12*q)*j-2*u)*jj-6*sq(j)*q*u-2*j*U+4*kp);
 A4 Fpp=bp2/2+bp*L+B0*(Lp+2*M)+O+U2*y+3*u*U*dy+u*sq(u)*ddy;
 return Fpp.range().l>0;
 }catch(Retry&){return false;}
}
bool test(Box box,bool debug=false){
 auto [d,q,r,b]=box;
 I a=sq(d)*q,z=1-2*d+a;
 if(z.h<0)return true;
 z.clip(0,1);
 I p=d*q*r;
 p.clip(0,.1328125);if(p.empty())return true;
 I l=(1-b)/(1-p),s=2*b+l;
 s.clip(1,2);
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
 I W=1+2*r*(1-d*q)+sq(r)*q*z;
 I R=(1-2*p)*W+2*r*(1-p)*(1-d*q+r*q*z);
 I B=1+C+l*H*a*R/(4*e);
 I S=H*d*r*(1-p)*W-sq(D*R)/(16*e);
 if(S.h<0)return true;
 S=pos(S);
 if(B.l<=0)return false;
 I T=2*S/(B+root(sq(B)+sq(l*d*q)*S/e));
 T.clip(0,sq(r).h);if(T.empty())return true;
 I N=pos(sq(r)-T);
 I delta=sq(l*d*q)*T;delta.clip(0,sq(l*p).h);
 I A=w*(1-delta),Q=Y*b*(b+l)/(1-delta);
 I h=A/J,g=Q/J;g.clip(0,.5);if(g.empty())return true;
 I t=pos(4*h*g);if(t.h>.875)return false;
 I hp=lookup(t,0),hpp=lookup(t,1),hppp=lookup(t,2);
 I dt=4*h*(1-2*g),dtt=8*h*(3*g-2),dttt=24*h*(3-4*g);
 I f=D/J,L=f*(-.5+dt*hp);
 I M=sq(f)*(.5+dtt*hp+sq(dt)*hpp);
 I O=sq(f)*f*(-1+dttt*hp+3*dt*dtt*hpp+dt*sq(dt)*hppp);
 I j=sq(d)+(1-a)*(2*d*r+(1-a)*N),k=2*z*d*T;
 I u=1+d*(4*d-2)-3*a+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q))));
 u=pos(u);
 I B0=(3*j*q-1)/2;
 auto [y,dy,ddy]=radial(q);
 I F=B0/2+L+u*y;
 if(F.h<0)return true;
 if(u.h>0)y.clip(((-B0/2-L)/u.h).l,1);
 if(y.empty())return true;
 I jj=j*((4-6*q)*j-3*u+2)+4*k;
 I U=j*(j*(16+q*(13.5*q-30))+(1.5*q-8)*u+4-3*q)+(16-12*q)*k+u*(1.5-u)-.5;
 I bp=1.5*q*(j*((4-6*q)*j-2*u+2)+4*k);
 I Lp=B0*L+M;
 I Fp=bp/2+Lp+U*y+sq(u)*dy;
 if(!Fp.zero()||(bp/2+Lp+y*(U+sq(u)*y)).h<0)return true;
 I kp=(-B0-2*u)*k;
 I U2=(j*(32+q*(27*q-60))+(1.5*q-8)*u+4-3*q)*jj+(j*((27*q-30)*j+1.5*u-3)-12*k)*q*u+((1.5*q-8)*j-2*u+1.5)*U+(16-12*q)*kp;
 I bp2=1.5*q*(u*(jj+j*u)+(2+(8-12*q)*j-2*u)*jj-6*sq(j)*q*u-2*j*U+4*kp);
 I Fpp=bp2/2+bp*L+B0*(Lp+2*M)+O+U2*y+3*u*U*dy+u*sq(u)*ddy;
 if(debug){SHOW(F);SHOW(Fp);SHOW(Fpp);SHOW(j);SHOW(u);SHOW(L);SHOW(U);SHOW(U2);SHOW(delta);puts("");}
 return Fpp.l>0;
}
int deep=0;
void run(Box box,int depth=0){
 ++visits;if(visits%2000000==0){printf("%lld",visits);for(auto x:box)SHOW(x);puts("");fflush(stdout);}
 if(test(box)||(depth>=17&&affine(box)))return;
 if(depth>deep){deep=depth;if(depth>45){printf("%lld %d",visits,depth);for(auto x:box)SHOW(x);puts("");test(box,true);fflush(stdout);}}
 if(depth>=70){exit(1);}
 double best=-1;int k=0;
 double weights[]={1.5,1,1.3,.22};
 for(int i=0;i<4;i++){double a=box[i].width()*weights[i];if(a>best){best=a;k=i;}}
 Box t=box;t[k].h=box[k].l=box[k].mid();
 run(t,depth+1);run(box,depth+1);
}
int main(int argc,char** argv){
 readtab();mode=argc>1?atoi(argv[1]):0;
 run({I(0,.7265625),I(0,1),I(0,1),I(0,1)});
 printf("done %lld depth %d\n",visits,deep);
}
