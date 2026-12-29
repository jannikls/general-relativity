// Kerr-Newman extension of Kerr matching
#ifdef __clang__
#pragma clang fp contract(off)
#pragma clang fp exceptions(strict)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif
#include <flint/arb.h>
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>
#include <cfloat>
#include <limits>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Unsafe proof flags
#endif
namespace radial {
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && sizeof(long)>=8);
// Separate round-to-nearest operations, no contractions. Relative and absolute padding.
static_assert(FLT_EVAL_METHOD==0 && DBL_MANT_DIG==53 && DBL_MAX_EXP==1024);
inline double up(double x){return x+(abs(x)*0x1p-51+0x1p-1000);}
inline double dn(double x){return x-(abs(x)*0x1p-51+0x1p-1000);}
struct I {
 double l,h;
 I(double a=0):l(a),h(a){}
 I(double a,double b):l(a),h(b){}
 double mag()const{return max(abs(l),abs(h));}
 double mid()const{return (l+h)*0.5;}
};
I width(double r){return {-r,r};}
I operator+(I x,I y){return {dn(x.l+y.l),up(x.h+y.h)};}
I operator-(I x,I y){return {dn(x.l-y.h),up(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I operator*(double x,I y){return x>=0?I(dn(x*y.l),up(x*y.h)):I(dn(x*y.h),up(x*y.l));}
I inv(I x){assert(x.l>0);return {dn(1/x.h),up(1/x.l)};}
I operator/(I x,I y){return x*inv(y);}
I sq(I x){return {dn(x.l>0?x.l*x.l:x.h<0?x.h*x.h:0),up(x.mag()*x.mag())};}
I rt(I x){assert(x.l>0);return {dn(sqrt(x.l)),up(sqrt(x.h))};}
struct C{
 I a,b;
 C(I x=0,I y=0):a(x),b(y){}
 double mag()const{return rt(sq(I(a.mag()))+sq(I(b.mag()))+I(0x1p-500)).h;}
};
C operator+(C x,C y){return {x.a+y.a,x.b+y.b};}
C operator-(C x,C y){return {x.a-y.a,x.b-y.b};}
C operator*(C x,C y){return {x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a};}
C operator*(I x,C y){return {x*y.a,x*y.b};}
I norm(C x){return sq(x.a)+sq(x.b);}
C inflate(C x,double e){return {x.a+width(e),x.b+width(e)};}
C rot(C x){return {-x.b,x.a};}
I current(C y,C w){return y.a*w.b-y.b*w.a;}
struct Params{
 int m;
 I s,b,p,a,g,D,ss,scale,Bs,Ds,c,ap,comb;
 bool valid=true;
 Params(int M,I x,I L,I z,I gamma):m(M),s(m*x),g(gamma){
  scale=z*(1-2*x);
  Bs=L/(2*x);Bs.l=max(0.,Bs.l);
  b=Bs*scale;b.l=max(0.,b.l);
  p=1+b;ss=sq(s);
  Ds=m*(1-L);Ds.l=max(0.,Ds.l);
  comb=m*(1+L); D=Ds*scale;
  // 1-a solves x y^2+(1-2x)y=loss.
  I loss=(1-2*x)*(1-z)-x*sq(b);
  if(loss.h<0){valid=false;return;}
  loss.l=max(0.,loss.l);
  auto deficit=[&](I y,I X){return 2*y/(1-2*X+rt(sq(1-2*X)+4*X*y));};
  I y(max(0.,deficit(loss.l,x.l).l),deficit(loss.h,x.h).h);
  a=1-y;
  c=y*(2-y)-sq(b);c.l=max(0.,c.l);
  if(c.h<0){valid=false;return;}
  ap=2*p-c;
 }
};
C midpoint(C x);
struct Start{ C y,w; I cap; };
struct Mode:Params{
 I delta,u,A,cos2;
 C lam;
 Mode(Params h,I del):Params(h),delta(del){
  I k2=del*ss;
  u=ss+k2-sq(g);
  C e(sq(a)*k2,-2*sq(a)*s*g);
  assert(e.mag()<0.5);
  I diag=inv(2*m+3),off=diag*(4*m+4)/(I(2*m+3)*(2*m+5));
  I gap=4*m+6-2*I(e.mag());
  lam=inflate(C(I(m*(m+1)))+diag*e,(off*sq(I(e.mag()))/gap).h);
  cos2=diag+width((2*rt(off)*I(e.mag())/gap).h);
  A=lam.a+width((sq(g)*I(0,1)).h);
 }
 Start start(I u0,int n)const{
  I X=u0*scale;
  C om(s,g),K1=2*p*om;
  C f0=C(u*sq(p)+sq(m-a*s)-m*m-sq(a*g),-2*a*g*(m-a*s))+lam+rot(K1);
  C f1=X*(C(2*p*u)+2*rot(om)),f2(u*sq(X));
  I B=I(f0.mag())+f1.mag()+f2.mag();
  assert(B.h<n*(n+1));
  C c(1),old,older,y=c,w;
  I err=0,total=0;
  for(int j=0;j<=n+2;j++){
    C v=(f0+(2*j)*rot(K1)-C(I(j*(j+1))))*c+
         (f1+(2*(j-1)*X)*rot(om))*old+f2*older;
    older=old;old=c;
    if(j<n){
      C den=(j+1)*C(2*(j+1)*Bs+2*ap*g/scale,2*Ds);
      C cen(den.a.mid(),den.b.mid());
      C z=(u0/norm(cen))*(v*C(cen.a,-cen.b));
      I d=I((den-cen).mag())/rt(norm(den));
      c=inflate(z,(d*z.mag()).h);
      total=total+c.mag();y=y+c;w=w+(j+1)*c;
    }else{err=err+v.mag();c=C();}
  }
  I e=err/(n*(n+1)-B);
  y=inflate(y,e.h);w=inflate(w,(n*e).h);

  // Factored current. For |V-1| <= E rho/X split at rho=X/1024.
  I E=total+e;
  I cap=D.h*(1+2*E/1024+sq(E/1024))+
    2*g*D.h*(sq(p+X)+sq(a))*(2*E+sq(E))*7/X;
  return {y,w,cap/(X+2*b)};
 }
 // t in [0,1], u=X(1+ht). z=u P_u/P, after removal of the horizon phase.
 bool phase(I &X, C &z,double &rad,I &j,double h)const{
   constexpr int n=4;
   I R=scale*X,r=p+R,H=h*R,U=h*X,den=X+2*Bs;
   C om(s,g),k=C(-Ds,ap*g/scale)+X*((p+r)*om);
   C f0=C(u*sq(r)+sq(m-a*s)-m*m-sq(a*g),-2*a*g*(m-a*s))+lam+2*r*rot(om);
   C f1=H*(C(2*r*u)+2*rot(om)),f2(u*sq(H));
   C lin=C(X)-2*rot(k),lin1=C(U)-4*(r*U)*rot(om),lin2=(-2*U*H)*rot(om);
   C y[n+1];y[0]=z;
   I tail=0;
   C pre;
   for(int i=0;i<=2*n+1;i++){
    C sqy;
    for(int k=max(0,i-n);k<=i/2;k++)sqy=sqy+(k*2==i?1:2)*(y[k]*y[i-k]);
    C v=(i==0?U*f0:i==1?U*(f1+h*f0):i==2?U*(f2+h*f1):i==3?(h*U)*f2:C());
    if(i<=n)v=v-h*(lin*y[i])-(i*(h*den+U))*y[i];
    if(i>0 && i<=n+1)v=v-h*(lin1*y[i-1])-((i-1)*h*U)*y[i-1];
    if(i>1 && i<=n+2)v=v-h*(lin2*y[i-2]);
    v=v-h*(den*sqy+U*pre);pre=sqy;
    if(i<n){
     y[i+1]=midpoint(inv((i+1)*den)*v);
     v=v-((i+1)*den)*y[i+1];
    }
    tail=tail+v.mag();
   }
   I defect=tail/den;
   C end=y[0];
   I minimum=y[0].a;
   for(int i=1;i<=n;i++){end=end+y[i];minimum=minimum+I(min(0.,y[i].a.l));}
   // Bound the differential inequality for distance from the proposal.
   I damp=2*minimum+X/den;
   auto change=[&](I bound){
    I a=damp-bound;
    return a.l>0?h*a/(1+h):h*a;
   };
   I bound=2*(I(rad)+defect)+1e-14;
   if(change(bound).l<-.5 || bound.h>3)return false;
   I d=change(bound);
   I decay=inv(1+d+sq(d)/2+d*sq(d)/6);
   I next=I(rad)*decay+defect*I(max(1.,decay.h));
   rad=(next+(end-midpoint(end)).mag()).h;
   z=midpoint(end);
   I mean=y[0].a-bound;
   for(int i=1;i<=n;i++)mean=mean+y[i].a/(i+1);
   I rate=(2*mean+X/den);
   I a0=2*minimum+X/den-2*bound;
   d=h*(a0*(1-h/2+h*h/3-h*h*h/4+I(0,h*h*h*h/5+1e-14))+(rate-a0)/(1+h));
   if(d.l<-.75)return false;
   decay=inv(1+d+sq(d)/2+d*sq(d)/6);
   I force=change(2*bound);
   if(force.l<-.75)return false;
   I mult=inv(1+force+sq(force)/2+force*sq(force)/6);
   I source=eval(I(X.l,(X+U).h)).d;
   j=I((j*decay+2*h*g*I(max(0.,-source.l))*I(max(1.,mult.h))).h);
   X=X+U;
   return j.h<1e6;
 }
 // Real potential, its first three log derivatives, and D in j'=-2 gamma D |Y|^2
 struct Jet { I v,v1,v2,v3,d; };
 Jet eval(I u0)const{
  I r0=scale*u0;
  I r=p+r0,den=inv(r0+2*b),U=2*Bs/(u0+2*Bs),T=1-U;
  if(U.l>0.5)T=u0/(u0+2*Bs);
  I t1=T*U,t2=t1*(U-T),t3=t1*(1-6*t1);
  I Z=ss*r,Z1=ss*r0;
  I F=A+delta*ss*sq(r)-2*Z+c*ss+sq(g)*(2*r-c);
  I F1=2*(delta*r-1)*Z1+2*sq(g)*r0,F2=F1+2*delta*Z1*r0,F3=F1+6*delta*Z1*r0;
  I c=comb/(u0+2*Bs),L=2*s-c;
  if(Bs.l>0.1)L=(2*s*u0-Ds)/(u0+2*Bs);
  I L1=T*c,L2=L1*(1-2*T),L3=L1*(1-6*t1);
  I hard=T*(1+U)/4;
  I v=hard+T*F-sq(L)+sq(g*(2*r-this->c)*den);
  I v1=t1*U/2+t1*F+T*F1-2*L*L1;
  I v2=(t2*U-sq(t1))/2+t2*F+2*t1*F1+T*F2-2*(sq(L1)+L*L2);
  I v3=(t3*U-3*t2*t1)/2+t3*F+3*(t2*F1+t1*F2)+T*F3-2*(3*L1*L2+L*L3);
  // 4 g^2 (1+(1-b)/(rho+d))^2
  I M=g*(2*(1-b)-this->c)*den,H=2*g+M,M1=-T*M,M2=M1*(1-2*T),M3=M1*(1-6*t1);
  I d=T*s*(sq(r)+2*r-this->c+sq(a)*cos2)+(2*r-this->c)*den*L;
  return {v,v1+2*H*M1,v2+2*(sq(M1)+H*M2),v3+2*(3*M1*M2+H*M3),d};
 }
};
struct Mesh{
 double h;
 I step,h2,h3,h4;
 Mesh(int n):h(1.0/n){
  assert(n>0 && (n&(n-1))==0);
  arb_t z;arb_init(z);arb_one(z);arb_div_ui(z,z,n,96);arb_exp(z,z,96);
  arf_t lo,hi;arf_init(lo);arf_init(hi);
  arb_get_interval_arf(lo,hi,z,96);
  step={arf_get_d(lo,ARF_RND_FLOOR),arf_get_d(hi,ARF_RND_CEIL)};
  arf_clear(lo);arf_clear(hi);arb_clear(z);
  h2=I(h*h)/2;h3=h2*h/3;h4=h3*h/4;
 }
};
struct Mat{I a,b,c,d;};
Mat operator*(Mat m,Mat n){
 return {m.a*n.a+m.b*n.c,m.a*n.b+m.b*n.d,m.c*n.a+m.d*n.c,m.c*n.b+m.d*n.d};
}
C midpoint(C x){return C(x.a.mid(),x.b.mid());}
C quotient(C a,C b){return inv(norm(b))*(a*C(b.a,-b.b));}
Mat transfer(double h,I h2,I h3,I h4,I v,I v1,I v2,I V,I V1,I V2,I V3){
   // real transition with Taylor remainder through fourth derivatives
   I ma=inv(1-h2*I(V.mag())),mb=h*ma,mc=h*I(V.mag())*ma;
   I A=V2+sq(V),B=2*V1,C4=V3+4*V*V1,E=3*V2+sq(V);
   I aa=1+width((h2*I(V.mag())*ma).h),bb=width(mb.h),cc=width(mc.h),dd=1+width((h*I(V.mag())*mb).h);
   return {1+h2*v+h3*v1+h4*(A*aa+B*cc),h+h3*v+h4*(A*bb+B*dd),
     h*v+h2*v1+h3*(v2+sq(v))+h4*(C4*aa+E*cc),1+h2*v+2*h3*v1+h4*(C4*bb+E*dd)};
}
I weight(const Mode&q,I X,I end,double h,I D){
    I r0=q.scale*X,P=q.p,den=inv(r0+2*q.b),T=r0*den;
    I D0=T*q.s*(sq(P)+2*P-q.c+sq(q.a)*q.cos2+(2*P+2)*r0*(1+h/2)+sq(r0)*(1+h));
    I rho=I(X.l,end.h)*q.scale;
    I tail=(2*(q.p+rho)-q.c)*(2*q.s*rho-q.D)/sq(rho+2*q.b);
    return I(tail.l>=0?max(D.l,(D0+tail).l):D.l);
}
struct Test{
 double limit=1,ratio=1e40;
 bool tail=false,two=false;
 int steps=0;
 // At a possible match the recessive end must have j/(2 gamma |Y|^2)
 // above a bound obtained from backward transfer from the forbidden region.
 bool exterior(const Mode&q,const Mesh& grid,I X,I initial,I loss,C Y,C W){
  auto [h,step,h2,h3,h4]=grid;
  if(norm(Y).l<=0 || q.delta.l<0.0199 || q.delta.h>0.1 || q.s.l<0.347 || q.b.h>0.6)return false;
  assert(q.m==1 && q.scale.l==1 && q.g.h<0.000002);
  I meet=X;
  int count=0;
  bool far=q.delta.l<.04 || q.s.l<.35;while(X.l<(far?150:76)){X=X*step;count++;}
  // Apply the exponential barrier with c=1/32.
  I slope(0,(X/4).h),mass(0,(far?32*X+1024:16*X+256).h);
  I down=inv(step);
  for(int n=count;n>0;n--){
   steps++;
   I end=X;X=X*down;
   auto [v,v1,v2,v3,d]=q.eval(X);
   auto [V,V1,V2,V3,D]=q.eval(I(X.l,end.h));
   if(D.l<=0)return false;
   I phi=2*q.g*mass,noise=2*q.g*D,mx=I(V.mag())+noise,gap=1-h2*mx;
   if(gap.l<=0)return false;
   I ymax=(1+h*(I(slope.mag())+I(phi.h)))/gap;
   Mat t=transfer(h,h2,h3,h4,v,v1,v2,V,V1,V2,V3);
   // In the reversed time chart the real matrix has swapped diagonal.
   I den=t.d+t.b*slope;
   I e=noise*ymax/(1-h2*I(V.mag()));
   I lo=den-h2*e;
   if(!(lo.l>0))return false;
   I r=(t.c+t.a*I(slope.l))/(t.d+t.b*I(slope.l));
   I u=(t.c+t.a*I(slope.h))/(t.d+t.b*I(slope.h));
   I z(r.l,u.h);
   I mag=I(z.mag())+phi/sq(den);
   I err=sq(phi)*I(t.b.mag())/(sq(den)*den)+(h*e+mag*h2*e)/lo;
   slope=z+width(err.h);
   I normy=sq(den+width((h2*e).h))+sq(I(t.b.mag())*phi+h2*e);
   // Upper bound needs both signs of imaginary error, lower uses only real.
   I avg=(1+lo)/2-h2*mx*ymax/6;
   if(avg.l<=0)return false;
   I ml=(I(mass.l)+h*weight(q,X,end,h,D)*sq(avg))/I(normy.h);
   I mh=(I(mass.h)+h*D*sq(ymax))/sq(I(lo.l));
   mass=I(ml.l,mh.h);
   if(!(mass.h<1e8 && slope.mag()<1000))return false;
  }
  assert(X.l<=meet.h && X.h>=meet.l);
  I total=loss+I(mass.l)*norm(Y);
  if(total.l>0)ratio=min(ratio,(I(initial.h)/(2*I(q.g.l)*I(total.l))).h);
  if(ratio<limit)return true;
  I inner=(Y.a*W.a+Y.b*W.b)/norm(Y);
  return inner.l > -slope.l || inner.h < -slope.h;
 }
 bool run(Mode q,const Mesh& grid,bool dual=false){
  auto [h,step,h2,h3,h4]=grid;
  I X=max(q.Ds.mid()*(q.m==1?0.164:0.093),0.12*q.Bs.mid());
  if(X.l<=0 || norm(C(2*q.Bs+2*q.ap*q.g/q.scale,2*q.Ds)).l<=0)return false;
  auto [Y,W,cap]=q.start(X,q.m==1?10:13);
  I j=cap;
  I loss=0;
  bool normalize=true;
  C z;
  double rad=0;
  if(normalize){
   if(norm(Y).l<=0)return false;
   z=midpoint(quotient(midpoint(W),midpoint(Y)));
   rad=(I((W-z*Y).mag())/rt(norm(Y))).h;
   j=I((j/norm(Y)).h);
   while(q.Bs.l<.18 && X.l<.72 && X.l*q.scale.l<.35){
     steps++;
     if(!q.phase(X,z,rad,j,X.l<.32?.125:.1875))return false;
   }
   C K=C(-q.Ds,q.ap*q.g/q.scale)+X*((2*q.p+X*q.scale)*C(q.s,q.g));
   C next=z+inv(X+2*q.Bs)*(C(X/2)-rot(K));
   z=midpoint(next);
   rad=(I(rad)+(next-z).mag()).h;
   Y=C(1);W=inflate(z,rad);
  }
  Mat block{1,0,0,1};
  C by=Y,bw=W;
  bool moving=false;
  I pos(max(0.,q.delta.l),max(0.,q.delta.h));
  I H=1+2*pos/(1+pos),cost=pos*(1-pos)/(1+pos)*q.s+0.0011;
  I C0=q.A+0.25+(q.c-6)*q.ss;
  if(C0.l<=0)return false;
  I k0=H*rt(C0);
  for(int it=0;it<1200 && X.h*q.scale.h<160;it++){
   steps++;
   I end=X*step;
   auto [v,v1,v2,v3,d]=q.eval(X);
   auto [V,V1,V2,V3,D]=q.eval(I(X.l,end.h));
   if(!normalize && X.l>=1 && X.h<=40 && (2*q.s*X-q.D).l>=0 && q.b.h<=.55){
     I phi=inv(1+sq(X/8192)),K=k0*X/(X+2*q.b);
     I e=phi*norm(W+(H/(2*phi))*Y)+(K-sq(H)/(4*phi)-phi*v)*norm(Y);
     I total=loss+e/cost;
     if(total.l>0)ratio=min(ratio,(I(j.h)/(2*I(q.g.l)*I(total.l))).h);
     if(ratio<limit){tail=true;return true;}
   }
   I noise=2*q.g*I(D.mag()),mx=I(V.mag())+noise;
   I gap=1-h2*mx;
   if(gap.l<=0)return false;
   I ymax=(I(Y.mag())+h*I(W.mag()))/gap;
   if(!(ymax.h<1e10) || (!normalize && (X.l>60 || (Y.a.l<=0 && Y.a.h>=0 && W.a.l<=0 && W.a.h>=0))))return false;
   I ma=inv(1-h2*I(V.mag()));
   Mat t=transfer(h,h2,h3,h4,v,v1,v2,V,V1,V2,V3);
   // imaginary forcing remainder via Duhamel
   I e=noise*ymax*ma;
   if(normalize){
     C den=C(t.a)+t.b*z,num=C(t.c)+t.d*z;
     if(norm(den).l<=0)return false;
     C Z=midpoint(quotient(midpoint(num),midpoint(den)));
     I lower=rt(norm(den));
     I g1=lower-I(t.b.mag())*rad,g2=g1-h2*e;
     if(g2.l<=0)return false;
     I radius=I((num-Z*den).mag())/lower+I(rad)/(lower*g1);
     rad=(radius+(h*e+(I(Z.mag())+radius)*h2*e)/g2).h;
     z=Z;
     j=(j+2*h*q.g*I(max(0.,-D.l))*sq(ymax))/sq(g2);
     if(!(j.h>=0 && rad<4 && j.h<1e6))return false;
     W=inflate(z,rad); Y=C(1);
     if(end.l*q.scale.l>=(q.m==1?1.0:0.5)){
      // A short final log-time step to a common radius across the parameter box.
      I start=end*q.scale;
      q.comb=q.comb*q.scale;q.scale=1;q.Bs=q.b;q.Ds=q.D;
      end=I(start.h);
      I dt(0,(end/I(start.l)-1).h);
      auto jet=q.eval(start);
      W.b=I(0,j.h);
      if(W.a.l<=0 || jet.d.l<0 || W.b.h>1)return false;
      // Riccati tube. j/|Y|^2 decreases as long as the real slope stays positive.
      I tube=W.a+width(0.25);
      if(tube.l<=0)return false;
      I change=dt*(jet.v-sq(tube)+sq(W.b));
      if(change.mag()>=0.25)return false;
      for(int k=0;k<3;k++)change=dt*(jet.v-sq(W.a+change)+sq(W.b));
      W.a=W.a+change;
      normalize=false;
      by=Y;bw=W;
     }
     X=end;
     continue;
   }
   // Use real reference columns as coordinates for the outer state.
   // Normalize each column using midpoint transfer, retaining all residuals.
   if(!moving && v.h<0){
     moving=true; block={1,0,0,q.m==2?2:1};
     by=Y;bw=inv(block.d)*W;
   }
   C newY,newW;
   if(moving){
     Mat p=t*block;
     block={p.a.mid(),p.b.mid(),p.c.mid(),p.d.mid()};
     I det=block.a*block.d-block.c*block.b;
     if(det.l<=0)return false;
     C f=inflate((p.a-block.a)*by+(p.b-block.b)*bw,(h2*e).h);
     C g=inflate((p.c-block.c)*by+(p.d-block.d)*bw,(h*e).h);
     by=by+inv(det)*(block.d*f-block.b*g);
     bw=bw+inv(det)*(block.a*g-block.c*f);
     newY=block.a*by+block.b*bw;
     newW=block.c*by+block.d*bw;
   }else{
     newY=inflate(t.a*Y+t.b*W,(h2*e).h);
     newW=inflate(t.c*Y+t.d*W,(h*e).h);
   }
   if(D.l>0){
    // Jensen on the vector, linear interpolation error <= h^2 sup |Y''|/12
    C avg=inflate(0.5*(Y+newY),(h2*mx*ymax/6).h);
    loss=loss+h*weight(q,X,end,h,D)*norm(avg);
   }else if(D.l<0)j=j+2*h*q.g*I(-D.l)*sq(ymax);
   if(loss.l>0)ratio=min(ratio,(I(j.h)/(2*I(q.g.l)*I(loss.l))).h);
   if(ratio<limit)return true;
   if(dual && X.l<10 && end.l>=10 &&
      exterior(q,grid,end,j,loss,newY,newW)){two=true;return true;}
   Y=newY;W=newW;
   X=end;
  }
  return false;
 }
};
}
