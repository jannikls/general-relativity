#include "interval.h"
using Box=array<I,4>;
struct Jet {
 I x;Box g;
 Jet(I v=0):x(v),g{}{}
 Jet(double v):Jet(I(v)){}
 Jet(I v,int i):Jet(v){g[i]=1;}
};
Jet operator+(Jet a,Jet b){a.x=a.x+b.x;for(int i=0;i<4;i++)a.g[i]=a.g[i]+b.g[i];return a;}
Jet operator-(Jet a,Jet b){a.x=a.x-b.x;for(int i=0;i<4;i++)a.g[i]=a.g[i]-b.g[i];return a;}
Jet operator*(Jet a,Jet b){Jet c(a.x*b.x);for(int i=0;i<4;i++)c.g[i]=a.x*b.g[i]+b.x*a.g[i];return c;}
Jet fun(Jet a,I v,I der){a.x=v;for(I& w:a.g)w=w*der;return a;}
Jet operator/(Jet a,Jet b){return a*fun(b,1/b.x,-1/sq(b.x));}
Jet sq(Jet a){return fun(a,sq(a.x),2*a.x);}
Jet root(Jet a){return fun(a,root(a.x),.5/root(a.x));}
struct result{Jet F,G,delta;};
bool cusp=false;
long long visits=0,ads=0,local=0;
result calculate(Box box){
 Jet d(box[0],0),q(box[1],1),p(box[2],2),b(box[3],3);
 Jet r=p/(d*q),a=sq(d)*q,z=1-2*d+a;
 z.x=pos(z.x);
 Jet l=(1-b)/(1-p),s=2*b+l,den=4*b*z+l*(z+2-2*d);
 Jet H=2*sq(l)/den,w=2*z/den;
 Jet X=1-w*s/2,D=H*d,J=D+3*s*X,Y=H+2*b*X-w*sq(b),C=Y*s/2+X*b*(b+l);
 Jet e=1-w;
 Jet W=a+2*p*(d-a)+sq(p)*z;
 Jet R=(1-2*p)*W+2*p*(1-p)*(d-a+p*z);
 Jet B=1+C+l*H*R/(4*e);
 Jet S=H*p*(1-p)*W-sq(H*R)/(16*e);
 Jet h=2*S/(B+root(sq(B)+sq(l)*S/e));
 Jet T=h/sq(d*q),N=(sq(p)-h)/sq(d*q);
 Jet delta=sq(l)*h;
 Jet A=w*(1-delta),Q=Y*b*(b+l)/(1-delta);
 Jet i=A/J,g=Q/J,t=4*i*g;
 assert(Y.x.l>0 && J.x.l>0 && (1-delta.x).l>0);
 I t0=t.x;t0.clip(0,.875);assert(!t0.empty()&&t.x.h<=.875&&t.x.l>=-1e-10);
 Jet hp=fun(t,lookup(t0,0),lookup(t0,1)),hpp=fun(t,lookup(t0,1),lookup(t0,2));
 Jet dt=4*i*(1-2*g),dtt=8*i*(3*g-2);
 Jet f=D/J,L=f*(dt*hp-.5);
 Jet M=sq(f)*(.5+dtt*hp+sq(dt)*hpp);
 Jet j=sq(d)+(1-a)*(2*d*r+(1-a)*N),k=2*z*d*T;
 Jet u=1+d*(4*d-2)-3*a+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q))));
 Jet B0=(3*j*q-1)/2;
 auto rad=radial(q.x);
 Jet y=fun(q,rad.y,rad.dy/q.x),dy=fun(q,rad.dy,rad.ddy/q.x);
 Jet F=B0/2+L+u*y;
 Jet U=j*(j*(16+q*(13.5*q-30))+(1.5*q-8)*u+4-3*q)+(16-12*q)*k+u*(1.5-u)-.5;
 Jet bp=1.5*q*(j*((4-6*q)*j-2*u+2)+4*k);
 Jet Fp=bp/2+B0*L+M+U*y+sq(u)*dy;
 return {F,Fp,delta};
}
bool test(Box box,bool debug=false){
 auto [d,q,p,b]=box;
 I a=sq(d)*q,z=1-2*d+a;
 if(z.h<0||p.l>(d*q).h)return true;
 z=pos(z);
 I l=(1-b)/(1-p),s=2*b+l;
 double lower=cusp?.00655:.0133;
 if(sq(l*p).h<lower)return true;
 I den=4*b*z+l*(z+2-2*d);
 if(den.l<=0)return false;
 I H=2*sq(l)/den,w=2*z/den;
 H.clip(0,(2*l/(z+2-2*d)).h);
 I den2=4*b+l*(1+2/(1-d));den2.clip(3,100);w.clip(0,(2/den2).h);
 if(H.empty()||w.empty())return true;
 I X=1-w*s/2;X.clip(.5,1);
 I D=H*d,J=D+3*s*X,Y=H+2*b*X-w*sq(b),C=Y*s/2+X*b*(b+l);
 I e=1-w;
 if(e.l<=0||J.l<=0||C.l<-.5)return false;
 I W=a+2*p*(d-a)+sq(p)*z,R=(1-2*p)*W+2*p*(1-p)*(d-a+p*z);
 I B=1+C+l*H*R/(4*e);
 I S=H*p*(1-p)*W-sq(H*R)/(16*e);
 if(S.h<0)return true;
 if(B.l<=0)return false;
 I h=2*pos(S)/(B+root(sq(B)+sq(l)*pos(S)/e));
 h.clip(0,sq(p).h);if(h.empty()||(sq(l)*h).h<lower)return true;
 I r=p/(d*q),N=pos(sq(p)-h)/sq(d*q);
 I u=1+d*(4*d-2)-3*a+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+sq(d)*(4-3*q))));
 I f=D/J;f.clip(0,(d/(3-2*d)).h);
 I Fmin=(3*(a+(1-a)*(2*p+(1-a)*q*N))-1)/4-f/2+pos(u)*radial(q).y;
 if(Fmin.l>0)return true;
 if(d.width()>.018||q.width()>.04||b.width()>.065||p.width()>.006)return false;
 ++ads;
 auto [F,G,V]=calculate(box);
 if(F.x.l>0||(cusp&&(!F.x.zero()||!G.x.zero()))||V.x.h<lower)return true;
 Box center{d.l,q.h,p.mid(),b.mid()};
 auto [f0,g0,v0]=calculate(center);
 auto range=[&](Jet j,I init){
   for(int i=0;i<4;i++)init=init+j.g[i]*(box[i]-center[i]);
   return init;
 };
 I fc=range(F,f0.x),gc=range(G,g0.x),vc=range(V,v0.x);
 if(fc.l>0||(cusp&&(!fc.zero()||!gc.zero()))||vc.h<lower)return true;
 I det=F.g[2]*G.g[0]-F.g[0]*G.g[2];
 if(F.g[2].l<=0||(cusp&&det.zero()))return false;
 I lambda=cusp?(V.g[2]*G.g[0]-V.g[0]*G.g[2])/det:V.g[2]/F.g[2];
 I mu=cusp?(V.g[0]*F.g[2]-V.g[2]*F.g[0])/det:I(0);
 I x=lambda.mid(),y=mu.mid();
 if((cusp||x.l>=0)&&range(V-Jet(x)*F-Jet(y)*G,v0.x-x*f0.x-y*g0.x).h<lower)return true;
 if(d.h>=.7265625||p.h>=.1328125||p.l<=.07||q.l<=.09||d.l<=.07||b.h>=1||(d*q).l<=p.h||h.l<=0||h.h>=sq(p).l)return false;
 if(u.l<=0||(Y*b*(b+l)/((1-sq(l)*h)*J)).h>=.5)return false;
 Jet K=V-Jet(lambda)*F-Jet(mu)*G;
 if(debug){SHOW(fc);SHOW(gc);SHOW(vc);SHOW(lambda);SHOW(mu);for(auto t:K.g)SHOW(t);puts("");}
 if(!cusp && V.g[2].l<=0)return false;
 if(!cusp && fc.h<0)return true;
 if(cusp&&z.l<=0)return false;
 if(b.l>0&&!K.g[3].zero())return true;
 if(cusp){
   if(q.h<1&&!K.g[1].zero())return true;
   if(b.h<.0005&&q.l>.9995&&d.l>.3515&&d.h<.3525&&p.l>.0815&&p.h<.0825&&K.g[3].h<0&&K.g[1].l>0){
     local++;return true;
   }
 }else{
   if(q.h>=1)return false;
   if(z.l>0&&!K.g[1].zero())return true;
   I tang=K.g[0]+K.g[1]*2*(1-d*q)/sq(d);
   if(!tang.zero())return true;
   if(b.h<.0005&&z.h<.0005&&d.l>.6257&&d.h<.6259&&p.l>.1049&&p.h<.10505&&K.g[3].h<0&&K.g[1].h<0){
     local++;return true;
   }
 }
 return false;
}
int deep=0;
void run(Box box,int depth=0){
 ++visits;
 if(test(box))return;
 deep=max(depth,deep);
 if(depth>=82){for(auto x:box)SHOW(x);puts("");test(box,true);exit(1);}
 double best=-1;int k=0;
 double weights[]={2,1,7,.65};
 for(int i=0;i<4;i++){double a=box[i].width()*weights[i];if(a>best){best=a;k=i;}}
 Box t=box;t[k].h=box[k].l=box[k].mid();
 run(t,depth+1);run(box,depth+1);
}
int main(int argc,char** argv){
 readtab();cusp=argc>1;
 run({I(.0625,.7265625),I(.078125,1),I(.068359375,.1328125),I(0,1)});
 printf("done %lld depth %d ad %lld local %lld\n",visits,deep,ads,local);
}
