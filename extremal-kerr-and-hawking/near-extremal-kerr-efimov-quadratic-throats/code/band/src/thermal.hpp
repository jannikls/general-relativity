#pragma once
#include "angular.hpp"
// Match in log(x), x=r-1. J differentiates with respect to L=-log(epsilon).
namespace radial {
struct J{
 R a,d;
 J(long v=0):a(v){}
 J(R x,R y=0):a(x),d(y){}
 friend J operator+(J f,J g){return {f.a+g.a,f.d+g.d};}
 friend J operator-(J f,J g){return {f.a-g.a,f.d-g.d};}
 friend J operator-(J f){return {-f.a,-f.d};}
 friend J operator*(J f,J g){return {f.a*g.a,f.a*g.d+f.d*g.a};}
 friend J operator/(J f,J g){R w=f.a/g.a;return {w,(f.d-w*g.d)/g.a};}
 R norm()const{return ab(a)+ab(d);}
};
using P=array<J,7>;
P operator+(P f,const P&g){for(int i=0;i<7;i++)f[i]=f[i]+g[i];return f;}
P operator-(P f,const P&g){for(int i=0;i<7;i++)f[i]=f[i]-g[i];return f;}
P operator*(const P&f,const P&g){
 P h{};
 for(int i=0;i<7;i++)for(int j=0;j+i<7;j++)h[i+j]=h[i+j]+f[i]*g[j];
 return h;
}
P operator*(J f,P g){for(auto &u:g)u=f*u;return g;}
P constant(J j){P p{};p[0]=j;return p;}
P deriv(const P&p){P d{};for(int i=1;i<7;i++)d[i-1]=i*p[i];return d;}
struct V{J f,v;}; // f and z f'(z)
struct Transfer {
 P a,b,c; bool singular;
 // t = (z-z0)/z0. u=mu^2, delta=angular separation constant - u.
 Transfer(J u,J delta,J eps,R z0,bool inner,bool horizon):singular(horizon){
   J h=inner?eps:J(1), X=h*J(z0);
   P w=constant(1);w[1]=1;
   P D=w*w-constant((inner?J(1):eps*eps)/J(sq(z0)));
   P x=X*w;
   P A=constant(delta*(delta+2)+6*u*eps*eps)-4*u*delta*x+
       2*u*(2*u-2-delta)*(x*x)+4*u*u*(x*x*x)+u*u*(x*x*x*x);
   a=D*A;
   b=6*(w*A)-D*deriv(A);
   c=(constant(6+delta)-2*u*x-u*(x*x))*A+D*deriv(deriv(A))-4*(w*deriv(A));
 }
 // Power series induction. The norm on dual numbers is |value|+|derivative|.
 V step(V y,R t,int N)const{
   int s=singular?1:0;
   R rho=2*ab(t), W=0, power=1;
   J inv=J(1)/a[s];
   // denominator a_s n(n-1) or a_1 n(n+2); the latter uses b_0=3a_1
   for(int k=1;k<=8;k++){
     power=power*rho;
     R w=0;
     if(s+k<=6)w=w+a[s+k].norm();
     if(s+k-1<=6)w=w+b[s+k-1].norm()/(N-1);
     if(s+k>=2&&s+k-2<=6)w=w+c[s+k-2].norm()/(N*(N-1));
     W=W+power*w;
   }
   if(!(inv.norm()*W<1)) cerr<<"sing "<<s<<" a "<<a[s].a<<" d "<<a[s].d<<" W "<<W<<" rho "<<rho<<endl;
   check(inv.norm()*W<1,"Taylor induction "+(inv.norm()*W).str());
   vector<J> f(N); f[0]=y.f; if(!s)f[1]=y.v;
   for(int n=2-s;n<N;n++){
     J v=0;
     for(int k=1;k<=min(n,8);k++){
       int i=n-k;J coef=0;
       if(k+s<=6&&i>1)coef=i*(i-1)*a[k+s];
       if(k+s-1<=6&&i)coef=coef+i*b[k+s-1];
       if(k+s>=2&&k+s-2<=6)coef=coef+c[k+s-2];
       v=v+coef*f[i];
     }
     f[n]=-inv*v/(n*(n-1+3*s));
   }
   J F=0,G=0;R C=0;
   for(int n=N-1;n>=0;n--){
      G=G*J(t)+F;F=F*J(t)+f[n];
   }
   // Only the last eight terms are needed to seed the induction.
   power=1;
   for(int i=0;i<N;i++){if(i>=N-8)C=C+power*f[i].norm();power=power*rho;}
   R err=C*pow2(1-N);
   auto widen=[](J v,R e){return J(pad(v.a,e),pad(v.d,e));};
   return {widen(F,err),widen(G,err*(N+1)/ab(t))*J(1+t)};
 }
};
V apply(V x,V y,V f){return {x.f*f.f+y.f*f.v,x.v*f.f+y.v*f.v};}
struct Phase{R angle,slope;};
Phase angle(V y,R nu){
 J g=(y.v+J(rat(5,2))*y.f)/J(nu);
 check(g.a.pos()||g.a.neg(),"vertical projective direction");
 return {atan(y.f.a/g.a), (g.a*y.f.d-y.f.a*g.d)/(sq(y.f.a)+sq(g.a))};
}
Phase integrate(bool inner,R nu,R delta,R u,R e,R stop){
 J eps(hull(0,e),pad(0,e));
 // |d separation/dL| <= (2u+4mu) eps^2
 J d(pad(delta,22*sq(e)),pad(0,22*sq(e)));
 R z=inner?R(1):R(24);
 V v{1,-24},w{1,-96};
 if(inner){
  Transfer a(u,d,eps,1,true,true);
  v=a.step({1,0},rat(1,8),208);z=rat(9,8);
  w=v;
 }else{
  v.v.d=w.v.d=pad(0,2400000*sq(e));
 }
 auto rotate=[&](V y){return V{y.f,(y.v+J(rat(5,2))*y.f)/J(nu)};};
 auto restore=[&](V y){return V{y.f,J(nu)*y.v-J(rat(5,2))*y.f};};
 v=rotate(v);w=rotate(w);
 int count=0;
 while(inner?z<stop:z>stop){
  R next=mid(z*(inner?(z<2?rat(33,32):rat(17,16)):rat(31,32)));
  if(inner?next>stop:next<stop)next=stop;
  R t=(next-z)/z;
  Transfer a(u,d,eps,z,inner,false);
  V x=a.step({1,0},t,208),y=a.step({0,1},t,208);
  x=rotate(apply(x,y,{1,J(-rat(5,2))}));
  y=rotate({y.f*J(nu),y.v*J(nu)});
  v=apply(x,y,v);
  if(!inner)w=apply(x,y,w);
  z=next;count++;
 }
 check(arb_equal(z.v,stop.v),"exact endpoint");
 v=restore(v);w=restore(w);
 Phase p=angle(v,nu);
 if(!inner){
   // Any infinity slope is a convex combination. Check no atan cut in between.
   J g=v.v+J(rat(5,2))*v.f,h=w.v+J(rat(5,2))*w.f;
   check((g.a*h.a).pos(),"infinity cone");
   auto q=angle(w,nu);
   p.angle=hull(p.angle,q.angle);
   // Derivative bound for the full initial slope interval, including p'(L).
   V box{{hull(v.f.a,w.f.a),hull(v.f.d,w.f.d)},
          {hull(v.v.a,w.v.a),hull(v.v.d,w.v.d)}};
   R den=hull(g.a,h.a);
   p.slope=nu*(den*box.f.d-box.f.a*(box.v.d+rat(5,2)*box.f.d))/sq(den);
 }
 cout<<(inner?"INNER":"OUTER")<<" steps "<<count<<" angle "<<p.angle<<" dL "<<p.slope<<endl;
 check(ab(p.slope)<R("1e-8"),"phase derivative");
 return p;
}
void tower(){
 R mu=R("2.30"),u=sq(mu),D=eigen(mu),nu=sqrt(-D),delta=rat(1,4)-D;
 R factor=exp(pi()/nu);
 cout<<"NU "<<nu.str(36)<<" FACTOR "<<factor.str(36)<<endl;
 R b=pow2(-48),B=pow2(24),e=pow2(-160);
 check(delta>R("0.45")&&delta<R("0.46")&&nu>R("0.45")&&nu<R("0.46"),"radial constants");
 check(4*u*sq(delta)<2*(2*u-2-delta)*delta*(delta+2),"quartic positive");
 Phase in=integrate(true,nu,delta,u,e,B),out=integrate(false,nu,delta,u,e,b);
 R H=1000*(b+1/sq(B)+e);
 check(H<R("2e-6")&&B*e<b,"central Gronwall");
 R previous=0;
 for(int n=14;n<=18;n++){
   R L=pad((n*pi()+out.angle-in.angle)/nu+log(B/b),2*H/nu);
   R ep=exp(-L);
   check(ep<e&&ep.pos(),"tower range");
   R temp=ep/(4*pi()*(1+ep));
   cout<<"KERR_T "<<n<<" L "<<L<<" T "<<temp;
   if(previous.pos()){
     R ratio=previous/temp;
     check(ab(ratio/factor-1)<R("1e-10"),"ratio");
     cout<<" ratio "<<ratio;
   }
   cout<<endl;previous=temp;
 }
}
}
