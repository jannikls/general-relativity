#pragma once
#include "angular.hpp"
#include "budget.hpp"
#include <climits>
#include <memory>
#include <unordered_map>
constexpr int NM=21;
inline const A&DE(){static A d(0);return d;} // finite records already enclose the shifted energies
inline const A&CAP(){static A d=5;return d;}            // gains use min(D,5), so the minorant has bounded variation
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
 f=fopen(("ratesK"+to_string(prec)).c_str(),"r");check(f,"rates");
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
 A p,t,hot,thlo,thhi,tabs,eps1,eps2;
 int i0,i1,j0,j1;bool use;
 vector<A> ratesAt;
 struct Hit{A l,r,d;};
 vector<Hit> prev;
 Kernel(A P,A T,A outer=0):p(P),t(T){
   A a=tmin(t);thhi=up(therm(a));thlo=low(therm(up(ab(t))));hot=hfun(a,up(ab(t)));tabs=up(ab(t));
   use=up(p)<8 && up(ab(t))<q(3,2);
   tie(i0,i1)=indices(px,p);tie(j0,j1)=indices(tx,t);
   if(use){
    if(0<outer){
     eps1=up(q(1001,1000)*pow(A(10),-8)/outer);
    }else{
     A lo=hi(low(p),low(pow(A(10),-7))),split=q(185,100000);
     A e=q(1001,1000)*pow(A(10),-16);
     if(!(split<lo))eps1=up(e/lo);
     if(!(p<split))eps2=up(e/hi(lo,low(split)));
    }
    check(eps1<pow(A(10),-7)&&eps2<pow(A(10),-13),"radial range");
   }
 }
 A band(A a,A z){
   if(!use||!( -A(6)<a))return -hot;
   if(ratesAt.empty())return band0(a,z);
   for(const auto& hit:prev)
    if(arb_equal(hit.l.a,a.a)&&arb_equal(hit.r.a,z.a))return hit.d;
   A D=band0(a,z);
   if(prev.size()<8)prev.push_back({a,z,D});
   return D;
 }
 A band0(A a,A z){
   check(!(14<z)&&!(z<a),"energy lookup");
   int l=indices(bx,a).first,u=indices(bx,z).second;
   long w=LONG_MAX;
   for(int i=i0;i<i1;i++)for(int j=j0;j<j1;j++){
    const long* row=&table[(i*Y+j)*Zn];
    for(int k=l;k<u;k++)w=min(w,row[k]);
   }
   check(w!=LONG_MAX,"empty band");
   int L=max(0,lower(a+6)),U=min(19,upper(z+6)-1),c=0,d=0;
   if(L>U){L=0;U=19;}
   for(int j=L;j<=U;j++){c=max(c,ck[j]);d=max(d,ci[j]);}
   check(c>0,"tolerance");
   A tol=q(92,10)*hi(c*eps1,d*eps2)+(0<eps1?q(12,1000000):q(1,10000000));
   return hi(-hot,low(small(CAP(),low(dy(w)*(w<0?thhi:thlo)))-tol));
 }
 A far(int k){
   if(ratesAt.empty())return far0(k);
   if(ratesAt[k]<0)ratesAt[k]=far0(k);
   return ratesAt[k];
 }
 A far0(int k){
   A M=hull(mval[k-1],mval[k]),r=p/sqrt(M),v=t/M;
   int i0=max(0,lower(r*40)),i1=min(132,upper(r*40));
   int j0=max(-44,lower(v*100)),j1=min(44,upper(v*100));
   check(-q(44,100)<v && v<q(44,100),"tau coverage");
   if(i0>=132)return A(0);
   int a=INT_MAX;
   for(int i=i0;i<max(i0+1,i1);i++)for(int j=j0;j<max(j0+1,j1);j++)a=min(a,rates[i][j+44]);
   check(a!=INT_MAX,"uncovered rate");
   static thread_local unordered_map<int,A> ex[NM];
   auto [it,newKey]=ex[k].try_emplace(a);
   if(newKey)it->second=exp(-q(a,10000)*(a>=0?mval[k-1]:mval[k]));
   return small(hot,up((FERMI?tabs:A(1))*thhi*it->second));
 }
};
// Process-local, single-precision lifetime. Direct cells at different latitudes
// have exactly the same p,t boxes. Explicitly check the identity at every hit.
Kernel& radialAt(int index,const A& p,const A& t){
 static thread_local vector<unique_ptr<Kernel>> saved;
 if(index<0){
  static thread_local unique_ptr<Kernel> scratch;
  scratch=make_unique<Kernel>(p,t);return *scratch;
 }
 if(index>=int(saved.size()))saved.resize(index+1);
 if(!saved[index]){
  saved[index]=make_unique<Kernel>(p,t);
  saved[index]->ratesAt.assign(17,A(-1));
 }
 auto& r=*saved[index];
 check(arb_equal(r.p.a,p.a)&&arb_equal(r.t.a,t.a),"cache key");return r;
}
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
  A floor=low(z-(2*b*R+g*sq(R))*q(1000001,1000000));
  if(!(0<floor))return out;
  A delta=low(sq(floor)*q(999999,1000000)-2*JJ*(b+g*R*q(1000001,1000000))-E-q(1,1000000));
  return 0<delta?small(out,up(out/sq(cosh(sqrt(delta)*R)))):out;
 }
};
struct Range{
 int l,h;A minus,plus;
};
pair<A,A> densities(int mode,const Range& a){
 long smallv=LONG_MAX,large=0;
 for(auto&v:{a.minus,a.plus}){
  A V=err(v,q(1,1000));
  int i=lower(V*50,MV+2),j=upper(V*50,MV+2);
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
 double lo=1e-3,hi=100;
 for(int i=0;i<60;i++){double l=sqrt(lo*hi);(JJ*JJ/(2*l*l)-2*k-2*l*p>0?lo:hi)=l;}
 return lo;
}
inline double dbl(const A&x){return arf_get_d(arb_midref(x.a),ARF_RND_NEAR);}
Part calc(A p,A t,A b,A g,A d,A k,int index){
 Kernel& K=radialAt(index,p,t);Part out;
 A y=root3(pos(up(p))),ku=up(k),pu=up(p),l;
 arb_set_d(l.a,lamopt(dbl(ku),std::max(1e-9,dbl(pu))));
 check(q(9,10000)<l && l<101,"oscillator");
 A floor0=low(-q(JJ*JJ,2)/l-2*l*ku-sq(l)*pu-q(1,100000)),Y=-floor0,bottom=low(floor0+sqrt(2*l*low(hi(low(p),0))));
 Site site{b,d,g,Y};
 vector<pair<A,A>> known;                       // (upper energy, lower mass) of identified ranks
 auto kn=[&](const A&z){A m=0;for(auto&r:known)if(r.first<z)m=m+r.second;return m;};
 A comp=bottom;
 if(bottom<28){
  A yy=hull(root3(hi(low(p),0)),y);
  A a=rootpos(k),s;
  arb_max(s.a,a.a,yy.a,prec);
  vector<Range> sections;
  bool good=0<s;
  if(good&&!(sq(yy)<k)){
   if(!(0<yy))good=false;
   else{
    A c=k/sq(yy),z=b/yy;      // u=y^2 x at x=xi=b/p, p=y^3
    if(!( -A(7)<c))good=false;
    int l=clamp(lower(100*c)+700,0,799),h=clamp(upper(100*c)+699,l,799);
    sections.push_back({l,h,-z,z});
   }
  }
  if(good&&!(k<sq(yy))){
   if(!(0<a))good=false;
   else{
    A r=g/(a*sqrt(a)),v=-d*sqrt(a)/(a+b);
    A plus=0<g?(a+b)*sqrt(a)/g:hull(1,10000);
    int l=clamp(lower(AR*r),0,AR-1),h=clamp(upper(AR*r)-1,l,AR-1);
    sections.push_back({AC+l,AC+h,v,plus});
   }
  }
  if(good&&!sections.empty()){
   int nr=MR;for(auto&a:sections)nr=min(nr,ranks(a.l));
   long edge=LONG_MAX;
   for(auto&a:sections)for(int m=a.l;m<=a.h;m++)edge=min(edge,nr<ranks(m)?angles[m].lev[nr].lo:angles[m].next);
   for(int mode=0;mode<nr;mode++){
    long lo=LONG_MAX,hi0=LONG_MIN;A lowD=100,highD=0;
    for(auto &a:sections){
     for(int m=a.l;m<=a.h;m++){auto& z=angles[m];lo=min(lo,z.lev[mode].lo);hi0=max(hi0,z.lev[mode].hi);}
     auto v=densities(mode,a);lowD=small(lowD,v.first);highD=hi(highD,v.second);
    }
    A E=s*hull(dy(lo),dy(hi0))+hull(-DE(),DE());
    if(E<28){
     A D=K.band(low(E)/2,up(E)/2);
     A ml=low(sqrt(s)*lowD),mh=up(sqrt(s)*highD);
     known.push_back({up(E),ml});
     if(0<D)out.gain=out.gain+ml*small(D,CAP());
     else out.loss=out.loss+small(mh,up(2*site.mass(up(E))))*(-D);
    }else if(low(E)<28)out.loss=out.loss+small(up(sqrt(s)*highD),up(2*site.mass(28)))*pos(-K.band(low(E)/2,14));
   }
   comp=hi(bottom,low(s*dy(edge)-DE()));
  }
  if(comp<28){
    A previous=0,z=28;
    for(int e2:{52,48,44,40,36,32,28,24,20,18,16,14,12,10,9,8,7,6,5,4,3,2,1,0,-400}){
     A e=q(e2,2),a=hi(comp,e),loss=-K.band((a-DE())/2,(z+DE())/2);
     if(previous<loss){out.other=out.other+(loss-previous)*pos(2*site.mass(z+DE())-kn(z+DE()));previous=loss;}
     if(!(comp<e))break;z=e;
    }
  }
 }
 A previous=0;
 for(int m=NM-1;m>=1;m--){
  if(m>16)continue; // E > 55 sqrt(55) paid by the exterior bound
  if(energy[m]<bottom)break;
  A D=K.far(m);
  if(previous<D){out.far=out.far+(D-previous)*pos(2*site.mass(energy[m]+DE())-kn(energy[m]+DE()));previous=D;}
 }
 out.gain=low(out.gain*q(999999,1000000));for(A*z:{&out.loss,&out.other,&out.far})*z=up(*z*q(1000001,1000000));
 return out;
}
