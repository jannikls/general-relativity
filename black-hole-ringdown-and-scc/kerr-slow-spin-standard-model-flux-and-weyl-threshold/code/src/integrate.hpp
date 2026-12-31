#pragma once
#include "angular.hpp"
#include <climits>
constexpr int NM=21;
inline A root3(A p){A v;arb_root_ui(v.a,p.a,3,prec);return v;}
inline A pos(A p){return hi(p,0);}
inline A small(A a,A b){return -hi(-a,-b);}
inline int upper(A x,int cap=100000){
 if(!arb_is_finite(x.a))return cap;
 if(x< -cap)return -cap;
 if(!(x<cap))return cap;
 return int(bound(x,0));
}
inline int lower(A x,int cap=100000){return -upper(-x,cap);}
inline A cut(A x,A l,A u){A y;check(arb_intersection(y.a,x.a,hull(l,u).a,prec),"intersection");return y;}
inline A rootpos(A x){
 A z;arb_nonnegative_part(z.a,x.a);arb_sqrtpos(z.a,z.a,prec);return z;
}
inline A tmin(A t){return arb_contains_zero(t.a)?A(0):low(ab(t));}
// upper bound of h(|t|) on the box: t/(e^{2 pi t}-1) is decreasing; t/(e^{2 pi t}+1) is not, so use end points and its maximum .044319...
inline A hfun(A lo,A hi0){
 if(!FERMI)return up(therm(lo)*exp(-pi()*lo));
 return small(q(4432,100000),up(hi0/(exp(2*pi()*lo)+1)));
}
vector<Record> angles(AC+AR);
vector<long> table(X*Y*Zn);
A px[X+1],tx[Y+1],bx[Zn+1],mval[NM],energy[NM];
int rates[132][88];
void readall(){
 FILE*f=fopen(gridName().c_str(),"rb");check(f&&fread(table.data(),sizeof(long),table.size(),f)==table.size()&&!fclose(f),"radial grid");
 f=fopen(angularName().c_str(),"rb");check(f&&fread(angles.data(),sizeof(Record),AC+AR,f)==AC+AR&&!fclose(f),"angular file");
 f=fopen(("rates"+to_string(prec)).c_str(),"r");check(f,"rates");
 for(auto&row:rates)for(auto&r:row)check(fscanf(f,"%d",&r)==1,"rate");
 fclose(f);
 for(int i=0;i<=X;i++)px[i]=gridP(i);
 for(int i=0;i<=Y;i++)tx[i]=gridT(i);
 for(int i=0;i<=Zn;i++)bx[i]=gridB(i);
 int e[NM]={92,96,100,105,110,115,120,130,140,155,170,190,220,260,310,400,550,750,1100,1600,2600};
 for(int i=0;i<NM;i++){mval[i]=q(e[i],10);energy[i]=mval[i]*sqrt(mval[i]);}
}
template<int n> pair<int,int> indices(const A(&p)[n],A x){
 int l=0,u=n-1;
 while(l+1<u){int m=(l+u)/2;if(p[m]<x)l=m;else u=m;}
 int b=l;u=n-1;
 while(l+1<u){int m=(l+u)/2;if(x<p[m])u=m;else l=m;}
 return {b,u};
}
struct Kernel{
 A p,t,hot,thlo,thhi,tabs;
 int i0,i1,j0,j1;bool use;
 Kernel(A P,A T):p(P),t(T){
   A a=tmin(t);thhi=up(therm(a));thlo=low(therm(up(ab(t))));hot=hfun(a,up(ab(t)));tabs=up(ab(t));
   use=up(p)<8 && up(ab(t))<q(3,2);
   tie(i0,i1)=indices(px,p);tie(j0,j1)=indices(tx,t);
 }
 A band(A a,A z){
   if(!use||!( -A(6)<a))return -hot;
   int l=indices(bx,a).first,u=indices(bx,z).second;
   long w=LONG_MAX;
   for(int i=i0;i<i1;i++)for(int j=j0;j<j1;j++){
    const long* row=&table[(i*Y+j)*Zn];
    for(int k=l;k<u;k++)w=min(w,row[k]);
   }
   check(w!=LONG_MAX,"empty band");
   return hi(-hot,low(dy(w)*(w<0?thhi:thlo)));
 }
 A far(int k){
   A M=hull(mval[k-1],mval[k]),r=p/sqrt(M),v=t/M;
   int i0=max(0,lower(r*40)),i1=min(132,upper(r*40));
   int j0=max(-44,lower(v*100)),j1=min(44,upper(v*100));
   if(i0>=132)return A(0);
   int a=INT_MAX;
   for(int i=i0;i<max(i0+1,i1);i++)for(int j=j0;j<max(j0+1,j1);j++)a=min(a,rates[i][j+44]);
   check(a!=INT_MAX,"uncovered rate");
   return small(hot,up((FERMI?tabs:A(1))*thhi*exp(-q(a,10000)*(a>=0?mval[k-1]:mval[k]))));
 }
};
struct Part{
 A gain,loss,other,far;
 A sum()const{return gain-loss-other-far;}
 void add(const Part&v,A a){gain=gain+a*v.gain;loss=loss+a*v.loss;other=other+a*v.other;far=far+a*v.far;}
 void show()const{for(auto&r:{gain,loss,other,far,sum()}){r.print(9);printf(" ");}}
};
struct Site{
 A b,d,g,Y;
 A mass(A E){
  A out=up(q(659,1000)*sqrt(pos(E+Y)));
  A z=tmin(d);
  if(z<1)return out;
  A w=sqrt(pos(E+2*JJ*b));
  if(z<w)return out;
  A R=low((z-w)/(3*b+rootpos(3*g*z)+q(1,1000)));
  if(!(0<R))return out;
  A floor=low(z-2*b*R-g*sq(R));
  if(!(0<floor))return out;
  A delta=low(sq(floor)-2*JJ*(b+g*R)-E);
  return 0<delta?small(out,up(out/sq(cosh(sqrt(delta)*R)))):out;
 }
};
struct Range{
 int l,h;A minus,plus;
};
pair<A,A> densities(int mode,const Range& a){
 long smallv=LONG_MAX,large=0;
 for(auto&v:{a.minus,a.plus}){
  int i=lower(v*50,MV+2),j=upper(v*50,MV+2);
  bool outside=i< -MV||j>MV;
  i=clamp(i,-MV,MV-1);j=clamp(j,i+1,MV);
  long mn=outside?0:LONG_MAX,mx=0;
  for(int m=a.l;m<=a.h;m++){
   const Level& rec=angles[m].lev[mode];
   for(int k=i+MV;k<j+MV;k++){mn=min(mn,rec.L[k]);mx=max(mx,rec.U[k]);}
  }
  if(smallv==LONG_MAX)smallv=0;smallv+=mn;large+=mx;
 }
 return {dy(smallv),dy(large)};
}
// V=(w^2-k)^2/p+2J w >= -J^2/(2l)-2 l k-l^2 p for every l>0 (w=B+gv); keeping 2 l p v^2 as an oscillator adds sqrt(2 l p) to the energy
inline double lamopt(double k,double p){
 double lo=1e-3,hi=1e4;
 for(int i=0;i<60;i++){double l=sqrt(lo*hi);(JJ*JJ/(2*l*l)-2*k-2*l*p>0?lo:hi)=l;}
 return lo;
}
inline double dbl(const A&x){return arf_get_d(arb_midref(x.a),ARF_RND_NEAR);}
// Energy tests and radial bounds depend on (p,t,k,g) only. Reuse across
// all the direct latitude intervals that share this integration cell.
struct Band { A top,cost; };
struct Rank { A top,D; bool full; };
struct Packet{
 A y,a,g,k,scale,Y;
 vector<Band> other,far;
 vector<Rank> ids;
 Range central{},well{};
 bool useC=false,useW=false;
 Packet(A p,A t,A K0,A G):g(G),k(K0){
  Kernel K(p,t);
  A ku=up(k),pu=up(p),l;
  arb_set_d(l.a,lamopt(dbl(ku),std::max(1e-9,dbl(pu))));
  A floor0=low(-q(JJ*JJ,2)/l-2*l*ku-sq(l)*pu);
  Y=-floor0;
  A bottom=low(floor0+sqrt(2*l*hi(low(p),0))),comp=bottom;
  if(bottom<28){
   y=hull(root3(hi(low(p),0)),root3(pos(up(p))));
   a=rootpos(k); A s;arb_max(s.a,a.a,y.a,prec);
   bool good=0<s;
   useC=!(sq(y)<k);useW=!(k<sq(y));
   if(useC){
    if(!(0<y))good=false;
    else{
     A c=k/sq(y); if(!(-A(7)<c))good=false;
     central.l=clamp(lower(100*c)+700,0,799);
     central.h=clamp(upper(100*c)+699,central.l,799);
    }
   }
   if(useW){
    if(!(0<a))good=false;
    else{
     A r=g/(a*sqrt(a));well.l=AC+clamp(lower(AR*r),0,AR-1);
     well.h=clamp(AC+upper(AR*r)-1,well.l,AC+AR-1);
    }
   }
   if(good&&(useC||useW)){
    scale=sqrt(s);
    int nr=useW?RR:MR;
    long edge=LONG_MAX;
    long lows[MR],highs[MR];fill_n(lows,MR,LONG_MAX);fill_n(highs,MR,LONG_MIN);
    auto inspect=[&](const Range& section){
     for(int m=section.l;m<=section.h;m++){
      edge=min(edge,nr<ranks(m)?angles[m].lev[nr].lo:angles[m].next);
      for(int i=0;i<nr;i++){auto& v=angles[m].lev[i];lows[i]=min(lows[i],v.lo);highs[i]=max(highs[i],v.hi);}
     }
    };
    if(useC)inspect(central);
    if(useW)inspect(well);
    for(int i=0;i<nr;i++){
     A E=s*hull(dy(lows[i]),dy(highs[i]));
     if(E<28)ids.push_back({up(E),K.band(low(E)/2,up(E)/2),true});
     else if(low(E)<28)ids.push_back({28,-pos(-K.band(low(E)/2,14)),false});
     else ids.push_back({28,0,false});
    }
    comp=hi(bottom,low(s*dy(edge)));
   }
   if(comp<28){
    A previous=0,z=28;
    for(int e2:{52,48,44,40,36,32,28,24,20,18,16,14,12,10,9,8,7,6,5,4,3,2,1,0,-400}){
     A e=q(e2,2),start=hi(comp,e),loss=-K.band(start/2,z/2);
     if(previous<loss){other.push_back({z,loss-previous});previous=loss;}
     if(!(comp<e))break;z=e;
    }
   }
  }
  A previous=0;
  for(int m=NM-1;m>=1;m--){
   if(energy[m]<bottom)break;
   A D=K.far(m);
   if(previous<D){far.push_back({energy[m],D-previous});previous=D;}
  }
 }
 Part at(A b,A d)const{
  Site site{b,d,g,Y};Part out;
  Range c=central,w=well;
  A mass[MR];
  if(!ids.empty()){
   if(useC){
    // b = p xi, p=y^3. The central site is y^2 xi.
    c.plus=b/y;
    c.minus=-c.plus;
   }
   if(useW){w.minus=-d*sqrt(a)/(a+b);w.plus=0<g?(a+b)*sqrt(a)/g:hull(1,10000);}
   for(size_t i=0;i<ids.size();i++){
    auto &r=ids[i];if(!r.full&&arb_is_zero(r.D.a))continue;
    auto v=densities(i,useC?c:w);
    if(useC&&useW){auto u=densities(i,w);v.first=small(v.first,u.first);v.second=hi(v.second,u.second);}
    if(r.full)mass[i]=low(scale*v.first);
    if(0<r.D)out.gain=out.gain+mass[i]*r.D;
    else out.loss=out.loss+small(up(scale*v.second),up(2*site.mass(r.top)))*(-r.D);
   }
  }
  auto charge=[&](const vector<Band>&bands,A& total){
   for(auto &z:bands){
    A known=0;
    for(size_t i=0;i<ids.size();i++)if(ids[i].full&&!(z.top<ids[i].top))known=known+mass[i];
    total=total+z.cost*pos(2*site.mass(z.top)-known);
   }
  };
  charge(other,out.other);charge(far,out.far);return out;
 }
};
Part calc(A p,A t,A b,A g,A d,A k){return Packet(p,t,k,g).at(b,d);}
