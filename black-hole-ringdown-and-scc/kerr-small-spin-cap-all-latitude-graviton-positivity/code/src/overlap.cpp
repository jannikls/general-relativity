#include "ctr.hpp"
// region B: kappa in [1/100,1], rho in [0,1e-12], tau in [-1/1000,.44], m in [0,.109].
// whole half period, W=kappa u=pi y/2+i kappa H, y in [0,1].
A densW(A rho,A t,A m,A eta,A kap,A y){
  const A m2=square(m),k2=square(kap);Z W(pi()*y/2,eta),s;acb_sin(s.a,W.a,prec);Z c=ccos(W),s2=s*s,sc=2*s*c,isc=1/sc,c2=ccos(W*2);
  Z f=(kap*t+rho*s2/(2*kap)+s2*s2/(4*k2*kap))*2*isc, fp=rho+s2/k2-2*kap*c2*isc*f;
  Z g0=m2*k2*(9-15*isc*isc),g1=-4*I*m*fp;
  A F=f.re(),G=f.im(),L=1+norm2(f),D=(fp*conj(f)).re(),d=2*square(G)/L,b2=L-d,r=-10000;check(0<b2,"frame");
  A v=m2*square(D*(1+d/L)-2*G*fp.im()/L)/b2;
  if(0<G)r=low((G*(1+g0.re())-F*g0.im()-(norm2(d+g0)+norm2(g1)+v)/(4*G))/b2);
  if(!(2<G)){Z e=Z(2*G*G-d,-2*F*G)-g0;A g=0;for(int j:{1,-1})g=g+sqrt(up((norm2(e+j*g1)+v)/b2))/2;r=hi(r,low(2*G-g));}
  return r;
}
int main(int argc,char**argv){
 init(argc,argv);int NK=atoi(argv[3]);int part=atoi(argv[4]),c0=argc>5?atoi(argv[5]):0,c1=argc>6?atoi(argv[6]):NK; // part 0: [.01,.1] , both parts integrate the whole half period, part 1: [.1,1]
 vector<pair<A,A>> ks;A base=part?q(1,10):q(1,100),lo=base;
 for(int i=0;i<NK;i++){A h1=(i==NK-1)?base*10:mid(exp(log(A(10))*(i+1)/NK)*base);ks.push_back({lo,h1});lo=h1;}
 vector<A> best(NK*23);vector<int> hb(NK*23);
 parallel((c1-c0)*23,[&](int id0){
  int id=id0+c0*23,i=id/23,j=id%23;A kap=hull(ks[i].first,ks[i].second),t=j?hull(q(2*(j-1),100),q(2*j,100)):hull(-q(1,1000),q(1,1000)),rho=hull(0,pow(A(10),-12));
  A btot=1000;for(int im=-1;im<3;im++){A m=im<0?hull(0,q(109,1000)):hull(q(im*109,3000),q((im+1)*109,3000));
  A b=-100000;
  for(int hh:{66,80,100}){
   A H=q(hh,100),out=0;
   if(!part||ks[i].second<q(38,100)){const int n=100;for(int s=0;s<4*n;s++)out=out+dens(rho,t,m,H,kap,slab(s,n))/n;
     // x in [4,pi/(2kappa)]: graded mesh in y, from y0=8 kappa/pi; the first slab starts below 4 (only counted if its bound is nonnegative or fully charged)
     A y0=low(8*kap/pi());double a=arf_get_d(arb_midref(y0.a),ARF_RND_DOWN);vector<double> g{a};while(g.back()<0.75)g.push_back(min(0.75,g.back()*1.006));{double b0=g.back(),kd=arf_get_d(arb_midref(ks[i].second.a),ARF_RND_NEAR),un=2*kd/3.141592653589793;vector<double> e;double w=0;while(w<1-b0){e.push_back(1-w);w+=max(0.04*un,0.02*w);}while(!e.empty()){if(e.back()>b0+1e-9)g.push_back(e.back());e.pop_back();}}
     A ex=0;for(size_t s=0;s+1<g.size();s++){A l,h;arb_set_d(l.a,g[s]);arb_set_d(h.a,g[s+1]);A z=densW(rho,t,m,kap*H,kap,hull(l,h))*(h-l);if(!(up(8*kap/pi())<l))z=-hi(0,-z);ex=ex+z;}
     out=out+ex*pi()/(2*kap);}
   else{const int n=600;for(int s=0;s<n;s++)out=out+densW(rho,t,m,kap*H,kap,slab(s,n))/n;out=out*pi()/(2*kap);}
   A v=low(out+pi()*t);check(arb_is_finite(v.a),"nonfinite");if(b<v){b=v;hb[id]=hh;} if((part?q(67,1000):q(349,1000))<b)break;
  }
  if(im<0){if((part?q(67,1000):q(349,1000))<b){btot=b;break;}continue;}if(b<btot)btot=b;}
  best[id]=btot;
 });
 A mn=1000,mp=1000;
 for(int i=c0;i<c1;i++){A r=1000,r2=1000;int jj=0;for(int j=0;j<23;j++){A z=best[i*23+j];if(z<r){r=z;jj=j;}if(z<r2)r2=z;}
  if(i%(NK/10)==0||!(0<r2)){printf("kappa %d from ",i);ks[i].first.print(5);printf(" worst ");r.print(5);printf(" at tau cell %d H %d ; again ",jj,hb[i*23+jj]);r2.print(5);puts("");}
  if(r<mn)mn=r;if(r2<mp)mp=r2;}
 printf("corrected overlap part %d cells %d..%d of %d minimum rate all tau ",part,c0,c1,NK);mn.print(8);printf(" duplicate ");mp.print(8);puts("");
}
