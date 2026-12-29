// Current comparison in logarithmic radius. Based on the Kerr radial flux
// method, with a different scale, charge envelopes and interval transfers.
#ifdef __clang__
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif
#include <grproof/heun_leaver.hpp>
#include "paired.hpp"
#include <cmath>
#include <iostream>
#include <sstream>
#include <map>
#include <algorithm>
#ifdef __FAST_MATH__
#error Requires strict arithmetic
#endif
namespace flow {
using namespace grproof;
using std::min;using std::max;
static_assert(std::numeric_limits<double>::is_iec559);
constexpr double goal=1.72440400090e-7;
double down(double a){require(std::isfinite(a),"overflow");return a-(std::abs(a)*0x1p-49+0x1p-900);}
double up(double a){require(std::isfinite(a),"overflow");return a+(std::abs(a)*0x1p-49+0x1p-900);}
struct D {
 double l,h;
 D(double x=0):l(x),h(x){}
 D(double a,double b):l(a),h(b){}
 friend D operator+(D a,D b){return {down(a.l+b.l),up(a.h+b.h)};}
 friend D operator-(D a,D b){return {down(a.l-b.h),up(a.h-b.l)};}
 friend D operator*(D a,D b){
  if(a.l>=0 && b.l>=0)return {down(a.l*b.l),up(a.h*b.h)};
  return {down(min(min(a.l*b.l,a.h*b.h),min(a.h*b.l,a.l*b.h))),
          up(max(max(a.l*b.l,a.h*b.h),max(a.h*b.l,a.l*b.h)))};
 }
 friend D operator/(D a,D b){
  require(b.l>0,"denominator");return a*D(down(1/b.h),up(1/b.l));
 }
};
D sq(D a){return a.l>=0?a*a:a.h<=0?a*a:D(0,up(max(a.l*a.l,a.h*a.h)));}
D root(D a){require(a.l>=0,"root");return {down(std::sqrt(a.l)),up(std::sqrt(a.h))};}
D ball(Arb a){return {arf_get_d(arb_midref(lower(a).v),ARF_RND_FLOOR),arf_get_d(arb_midref(upper(a).v),ARF_RND_CEIL)};}
D exponential(int i,int n){Arb z=Arb(i)/n;arb_exp(z.v,z.v,precision);return ball(z);}
struct Grid{
 std::vector<D> u;
 explicit Grid(int n){
  D t=exponential(-7,1),step=exponential(1,n);
  for(int i=0;i<=26*n;i++){u.push_back(t);t=t*step;}
 }
};
const Grid& grid(int n){
 thread_local std::map<int,Grid> grids;
 return grids.try_emplace(n,n).first->second;
}
struct State{
 D w=1,y=0,z=0,q=1;
 bool has=false;
 double bill=0,credit=0,best=1e200;
 bool advance(double v,double flux,D h,D cost){
  D t=v*sq(h);
  if(!(t.l>=-1 && t.h<=1))return false;
  // C=cosh(sqrt(t)), B=sinh(sqrt(t))/sqrt(t), and B(4t).
  D c=1,b=1,d=1,e=1;
  for(int j=8;j>=1;--j){
   c=1+c*t/((2*j-1)*(2*j));
   b=1+b*t/((2*j)*(2*j+1));
   d=1+d*(4*t)/((2*j)*(2*j+1));
   e=1+e*(4*t)/((2*j+2)*(2*j+3));
  }
  D err(-3e-12,3e-12);
  c=c+err;b=b+err;d=d+err;e=e+err;
  D W=w*c+y*(h*b),Y=y*c+w*(v*h*b);
  D Z=z*c+q*(h*b),Q=q*c+z*(v*h*b);
  if(!(W.l>0 && Z.l>0 && W.h<1e85 && Z.h<1e85))return false;
  D I=h*(sq(w)*(1+d)*.5+w*y*h*sq(b)+sq(y*h)*e/3);
  if(!(I.l>0))return false;
  if(flux>0)bill=(D(bill)+I*flux).h;
  else credit=(D(credit)-I*flux).l;
  if(has && credit>up(bill+best)){best=-1;return true;}
  double next=(D(credit)+cost*W/Z).h;
  best=has?min(best,next):next;has=true;
  w=W;y=Y;z=Z;q=Q;
  return true;
 }
};
struct Box{
 int m,j;
 D x,L,s;
 // L = 2bx/S, s=S/(1-2x), S=a-(2-c)x.
 bool test(double low,double high,double k,int n,int mode=0)const{
  D X=sq(x),B=L/(2*x),f=1-L,S=s*(1-2*x);
  S.l=max(0.,S.l);B.l=max(0.,B.l);f.l=max(0.,f.l);
  if((B*S).l>1)return true;
  D b=B*S;b.l=max(0.,b.l);b.h=min(1.,b.h);
  D p=1+b;
  // a >= x(1+a^2)+S, a<=1.
  double amin=max(0.,(x+S).l);
  for(int i=0;i<5;i++)amin=max(amin,(x*(1+sq(amin)+sq(b.l))+S).l);
  if((sq(amin)+sq(b.l)).l>1)return true;
  D loss=(1-2*x)*(1-s)-x*sq(b);
  double d=max(0.,loss.l);
  double amax=(1-2*D(d)/(1-2*D(x.l)+root(sq(1-2*D(x.l))+4*x.h*D(d))+1e-15)).h;
  if(loss.h<0 || amax<amin || (m==1 && amax<.09999) || (m==2 && amax<.19999))return true;
  D c(max(0.,(1-sq(amax)-sq(b.h)).l),min(1.,(1-sq(amin)-sq(b.l)).h));
  if(c.l>c.h)return true;
  D ap=2*p-c;
  D H=S/ap;H.l=max(0.,H.l);
  D base=(j*(j+1)-(2*(j-m)+1)*m*(1-root(1-(1-D(k))*X)))/(D(m)*m);
  D dc=1-D(k),h=D(1)/n;
  bool allow=high<(x/10).l && (m<=8||k>=.5);
  bool sign=allow &&
    ((b*x).l>up(12*high) || (S*f*X).l>up(12*high));
  if(mode==0 && !sign && allow){
   if(!test(low,high,k,n,1))return false;
   return test(low,high,k,n,2);
  }
  if(mode==1)sign=true;
  double hcap=(H/D(low)).h;
  if(mode==2){
   double lim=(24+12/X).h;
   if(S.l>(D(lim)*high).h)return true;
   S.h=min(S.h,(D(lim)*high).h);
   H.h=min(H.h,(D(S.h)/ap).h);
   hcap=min(hcap,(D(lim)/ap).h);
  }
  State st;
  const auto& a=grid(n).u;
  bool started=false,falling=false;
  D cost=D(hcap)/(4*m);
  // Positive hyperbolic multiplier, represented by exp(w).
  D initial=D(hcap)*m*f/2;
  double ew=(initial+root(1+sq(initial))).h;
  double ratio=1;
  for(int i=0;i<26*n;i++){
   D u(a[i].l,a[i+1].h),den=u+2*B,T(u.l/(u.l+2*B.h)-1e-14,u.h/(u.h+2*B.l)+1e-14);
   D r=1+S*(B+u);
   auto pole=[&](D v){return (4*x*v-sq(f))/sq(v+2*B);};
   D v=T*(base+c*X-2*r*X-dc*X*sq(r)-4*X);
   double pot=(m*m*(v+D(min(pole(u.l).l,pole(u.h).l)))+(1-sq(1-T))/4).l;
   D F=(1+2*u*H)*(f-2*x*u)/sq(den)-H*T*x*(sq(r)+2*r+D(-c.h,1-c.l+1e-14));
   if(!started){
    if(sign){
     if(pot>-(T/2).l*(m==3?8:m) && ((f-x*u*(r+p)).l>0 || (i==0 && B.l>.05))){
      st.y=T.l/2;started=true;
     }else continue;
    }else{
     double val=(D(pot)+m*m*D(f.h)*D(min(0.,F.l))*ratio).l;
     if(val>0){
      falling=true;
      D d=2*h*root(val);
      D poly=1;
      for(int l=9;l>=1;--l)poly=1+poly*d/l;
      ratio=(D(ratio)/poly).h;
      if((D(ew)*ratio).h<1)started=true;
     }else if(falling || F.l<0)return false;
     continue;
    }
   }
   if(!st.advance(pot,F.h,h,cost))break;
   if(st.best<0)return true;
  }
  return false;
 }
};
double ramp(double sig,double G){
 if(!(up(G*10)<sig))return 0;
 D e=D(G)/sig,start=2/(9*e);
 D loss=4+8*e/start+4*sq(e/start)+(1+4/sq(start))/sq(D(sig)*1.0986);
 D v=(2*(1-sq(e))-D(4)/3)*start/loss;
 return max(0.,(1-2*e/v).l);
}
struct Row{int id,m,j;double x,y,cap;};

bool visit(Box box,double g,double G,double k,int depth){

 if(box.test(g,G,k,depth<3?8:depth<6?16:depth<9?32:depth<12?48:depth<15?80:depth<18?144:256))return true;
 if(depth>=(box.m==3?22:17)){
  return false;}
 Box sub=box;
 bool freq=depth==8||depth==12||depth==15||depth==18||depth==21;
 bool ang=depth==0||depth==1||depth==3||depth==6||depth==9||depth==11||depth==14||depth==17||depth==20;
 D &u=freq?box.x:ang?box.L:box.s,&v=freq?sub.x:ang?sub.L:sub.s;
 u.h=v.l=(u.h+u.l)*.5;
 return visit(box,g,G,k,depth+1)&&visit(sub,g,G,k,depth+1);
}
std::string check(Row r){
 auto [id,m,j,x,y,cap]=r;

 double G=up(cap);
 if(m==1 && j==1 && y<=.00196){
  Arb a=y<.001?Arb(1):Arb(3)/4,h=a/(1+a*a);
  auto grid=neutral::mesh(128);
  for(int z=int(2048*x);z<int(2048*y);z++){
   Arb t=Arb(z)/2048,u=Arb(z+1)/2048,g("1.72440400089e-7");
   require(neutral::action(grid,1,t,u,1,g,h-t,neutral::asinh((h-t)/(2*g)),a,h,1),"paired");
  }
  if(y>.001)require(visit({1,1,{x,y},{0,.006},{.74,1}},goal,G,1,0),"low");
  G=goal;
 }
 if(j==m && ((m==1 && x<.12&&y>.00196)||(m==2 && x<.025))){
  static const auto mesh=neutral::mesh(128);
  for(double val:{1.5e-6,3e-6,1e-5,3e-5,1e-4,.0002,.0005,.001,.0015,.002}){
   if(val>=G)break;
   Arb v;arb_set_d(v.v,down(val));
   if(neutral::prove(mesh,m,Arb(long(x*2048))/2048,Arb(long(y*2048))/2048,v,1,j)){G=down(val);break;}
  }
 }
 for(double g:{.0002,1e-5,1.5e-6,goal}){
  if(g!=goal)g=down(g);
  if(g>=G||(g>goal && (m>=3||m!=j)))continue;
  double k=(m==1 && y<=.03125)?1:ramp(m*x,G);
  if(!visit({m,j,{x,y},{0,1},{0,1}},g,G,k,0))break;
  G=g;
 }
 require(G<=1.5e-6,"high band unresolved");
 std::ostringstream s;s<<id<<" "<<m<<" "<<j<<" "<<int(x*2048)<<" "<<int(y*2048)<<" "<<(G==goal?"E":"O");
 return s.str();
}
}
