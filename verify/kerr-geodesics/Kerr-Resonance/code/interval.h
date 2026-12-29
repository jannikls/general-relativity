#pragma once
#include <cmath>
#include <cfenv>
#include <cassert>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <array>
#ifdef NDEBUG
#error assertions required
#endif
#ifdef __FAST_MATH__
#error no fast math
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559);
struct I {
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double x,double y):l(x),h(y){}
 double mid()const{return (l+h)*.5;}
 double width()const{return h-l;}
 double mag()const{return max(abs(l),abs(h));}
 bool zero()const{return l<=0&&h>=0;}
 void clip(double a,double b){l=max(l,a);h=min(h,b);}
 void clip(I y){clip(y.l,y.h);}
 bool empty()const{return l>h;}
};
inline I wide(double l,double h){
 assert(l<=h && abs(l)<1e90 && abs(h)<1e90);
 double e=0x1p-51*max(abs(l),abs(h))+1e-80;
 return {l-e,h+e};
}
inline I operator+(I x,I y){return wide(x.l+y.l,x.h+y.h);}
inline I operator-(I x,I y){return wide(x.l-y.h,x.h-y.l);}
inline I operator-(I x){return {-x.h,-x.l};}
inline I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return wide(min(min(a,b),min(c,d)),max(max(a,b),max(c,d)));
}
inline I sq(I x){return wide(x.zero()?0:min(x.l*x.l,x.h*x.h),x.mag()*x.mag());}
inline I operator/(I x,I y){assert(y.l>0||y.h<0);return x*wide(1/y.h,1/y.l);}
inline I root(I x){assert(x.h>=0);return wide(sqrt(max(0.,x.l)),sqrt(x.h));}
inline I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
inline I hull(I x,I y){return {min(x.l,y.l),max(x.h,y.h)};}
inline void show(const char* s,I x){printf(" %s=[%.12g,%.12g]",s,x.l,x.h);}
#define SHOW(x) show(#x,x)
I tab[3585][6],yt[38][129];
void readtab(){
 static_assert(numeric_limits<double>::digits==53);
 assert(std::fegetround()==FE_TONEAREST);
 FILE* f=fopen("table.dat","r");assert(f);
 auto get=[&](){long long a;assert(fscanf(f,"%lld",&a)==1);return I(a*0x1p-41,(a+2)*0x1p-41);};
 for(auto &r:tab)for(I &x:r)x=get();
 for(auto &r:yt)for(I &x:r)x=get();
 fclose(f);
}
I lookup(I t,int i){
 assert(t.l>=0&&t.h<=.875);
 return hull(tab[(int)(4096*t.l)][i],tab[(int)ceil(4096*t.h)][i]);
}
I smallY(double q){
 assert(q>=0&&q<=.125);
 if(q<0x1p-41)return {0,yt[37][0].h};
 int i=clamp(-ilogb(q)-1,3,40);
 double j=ldexp(q,i+8)-128;
 assert(j>=0&&j<=128);
 return hull(yt[i-3][(int)j],yt[i-3][(int)ceil(j)]);
}
struct Rad {I y,dy,ddy;};
Rad radial(I q){
 if(q.l>=.125){
   I v=1-q;v.clip(0,.875);
   I y=lookup(v,3),dy=q*lookup(v,4);
   return {y,dy,dy-sq(q)*lookup(v,5)};
 }
 if(q.h>.125){
   auto l=radial({q.l,.125}),r=radial({.125,q.h});
   return {hull(l.y,r.y),hull(l.dy,r.dy),hull(l.ddy,r.ddy)};
 }
 I y=hull(smallY(q.l),smallY(q.h)),v=1-q;
 I dy=pos(sq(y)+q*(y-.1875)/v);
 return {y,dy,2*y*dy+q/v*(dy+(y-.1875)/v)};
}
