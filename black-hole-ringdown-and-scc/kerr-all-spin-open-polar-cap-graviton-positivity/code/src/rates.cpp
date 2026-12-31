// Certified contour rate on the axis: lower bound r of [pi t + M int_0^{pi/2kappa}(2G-C+-C-)dx]/M on cells (kappa, 1/M, tau=t/M), rho=p/sqrt M in [0,1/25].
// See ctr.hpp for the central density. The scaled chart below uses W=kappa u.
#include "ctr.hpp"
using namespace std;
A densW(A rho,A t,A m,A eta,A kap,A y){
  const A m2=square(m),k2=square(kap);Z W(pi()*y/2,eta),s;acb_sin(s.a,W.a,prec);Z c=ccos(W),s2=s*s,sc=2*s*c,isc=1/sc,c2=ccos(W*2);
  Z f=(kap*t+rho*s2/(2*kap)+s2*s2/(4*k2*kap))*2*isc, fp=rho+s2/k2-2*kap*c2*isc*f;
  Z g0=m2*k2*(9-15*isc*isc),g1=-4*I*m*fp;
  A F=f.re(),G=f.im(),L=1+norm2(f),D=(fp*conj(f)).re(),d=2*square(G)/L,b2=(sq(1+square(F))+2*square(F)*square(G)+square(square(G)))/L,r=-10000;if(!(up(d)<2))d=hull(0,2);if(A(3)<low(L))b2=L-d;if(!(0<b2))return r;
  A v=m2*square(D*(1+d/L)-2*G*fp.im()/L)/b2;
  if(0<G)r=low((G*(1+g0.re())-F*g0.im()-(norm2(d+g0)+norm2(g1)+v)/(4*G))/b2);
  if(!(2<G)){Z e=Z(2*G*G-d,-2*F*G)-g0;A g=0;for(int j:{1,-1})g=g+sqrt(up((norm2(e+j*g1)+v)/b2))/2;r=hi(r,low(2*G-g));}
  return r;}
#include <complex>
static double dbl_(const A&x){return arf_get_d(arb_midref(x.a),ARF_RND_NEAR);}
// double-precision scan that only PROPOSES the height H
double scan(double kap,double rho,double tau,double mm,double H){typedef complex<double> C;int n=300;double X=M_PI/(2*kap),Xc=min(X,40.),o=0;for(int i=0;i<n;i++){double y=(i+.5)/n,x=Xc*pow(y,1.5),w=Xc*1.5*sqrt(y)/n;C u(x,H),us=sin(2*kap*u)/(2*kap),sn=sin(kap*u),Zz=sn*sn/(2*kap*kap),f=(tau+rho*Zz+Zz*Zz)/us,fp=rho+2.*Zz-cos(2*kap*u)/us*f,g0=mm*mm*(9*kap*kap-15./(4.*us*us)),g1=C(0,-4)*mm*fp;
  double G=f.imag(),L=1+norm(f),d=2*G*G/L,b2=max(L-d,1e-12),Dd=(fp*conj(f)).real(),v=mm*mm*pow(Dd*(1+d/L)-2*G*fp.imag()/L,2)/b2,Cs=0;for(int s:{1,-1})Cs+=sqrt(norm(b2-(1.+f*f+g0+double(s)*g1))+v)/(2*sqrt(b2));o+=(2*G-Cs)*w;}return o+M_PI*tau;}
int main(int argc,char**argv){
 check(argc>=3,"arguments");prec=atoi(argv[1]);nt=atoi(argv[2]);check((prec==256||prec==512)&&nt==1,"resources");const int NK=34,NT=13;const int me[8]={0,17,25,36,50,69,87,109}; // 1/M in 1e-3
 vector<A> ke(NK+1);ke[0]=0;for(int i=1;i<=NK;i++)ke[i]=i==NK?A(1):mid(exp(log(A(100))*(i-1)/(NK-1))/100);
 check(ke[1]<q(1,100)||arb_contains(q(1,100).a,ke[1].a),"first edge");
 vector<string> out(NK*7*NT);
 int P0=argc>4?atoi(argv[3]):0,PN=argc>4?atoi(argv[4]):1;
 parallel(NK*7*NT,[&](int id){if(id%PN!=P0)return;int i=id/(7*NT),im=(id/NT)%7,it=id%NT;A kap=hull(ke[i],ke[i+1]),kb=ke[i+1],m=hull(q(me[im],1000),q(me[im+1],1000)),t=hull(q(-75+40*it,1000),q(-35+40*it,1000));
  // cap version: every m allowed. rho=p/sqrt(M) with p<=0.0503 sqrt(u), used only where rho<=1/25; alpha=4 kappa^2 rho<=251/100000 for a<=1/20
  A rho=hull(0,q(1,25));A best=-100000;int hb=0;if(i>0){A rm=q(251,100000)/(4*sq(ke[i]));if(rm<q(1,25))rho=hull(0,up(rm));}
  if(it==NT-1)t=hull(q(-75+40*it,1000),q(44,100));
  // skip cells that cannot occur: t<0 forces |t|<=.686
  vector<pair<double,int>> hs;{double kd=(arf_get_d(arb_midref(ke[i].a),ARF_RND_NEAR)+arf_get_d(arb_midref(kb.a),ARF_RND_NEAR))/2,md=(me[im]+me[im+1])/2e3,td=-.055+.04*it,rd=dbl_(rho);for(int hh=50;hh<=(i==0?145:240);hh+=5)hs.push_back({-scan(kd,rd,td,md,hh/100.),hh});sort(hs.begin(),hs.end());}
  for(int c=0;c<1;c++){int hh=hs[c].second;
   A worst=100000;const int NSUB=q(29,100)<kb?30:q(20,100)<kb?14:q(9,100)<kb?4:1;const A kfull=kap;for(int ks=0;ks<NSUB;ks++){A kap=NSUB==1?kfull:hull(ke[i]+(kb-ke[i])*ks/NSUB,ke[i]+(kb-ke[i])*(ks+1)/NSUB);
   A H=q(hh,100),o=0;
   if(kb<q(34,100)){const int n=150;for(int s=0;s<4*n;s++)o=o+dens(rho,t,m,H,kap,slab(s,n))/n;
    if(i>0){ // x in [4,pi/(2 kappa)] ; for i=0 the tail is nonnegative by tail.cpp (kappa<=1/100)
     A y0=low(8*kap/pi());double y=arf_get_d(arb_midref(y0.a),ARF_RND_DOWN);vector<double> g{y};while(g.back()<0.75)g.push_back(min(0.75,g.back()*1.007));{double b0=g.back(),kd=arf_get_d(arb_midref(kb.a),ARF_RND_NEAR),un=2*kd/3.141592653589793;vector<double> e;double w=0;while(w<1-b0){e.push_back(1-w);w+=max(0.04*un,0.02*w);}while(!e.empty()){if(e.back()>b0+1e-9)g.push_back(e.back());e.pop_back();}}
     A ex=0;for(size_t s=0;s+1<g.size();s++){A l,h;arb_set_d(l.a,g[s]);arb_set_d(h.a,g[s+1]);A z=densW(rho,t,m,kap*H,kap,hull(l,h))*(h-l);if(!(up(8*kap/pi())<l)&&0<z)z=0;ex=ex+z;}
     A pr=pi()/(2*kap);o=o+low(ex)*(0<low(ex)?low(pr):up(pr));}}
   else{vector<double> g{0.};double kd=arf_get_d(arb_midref(kb.a),ARF_RND_NEAR);while(g.back()<1)g.push_back(min(1.,g.back()+min(.0022,.0008+.012*g.back())));for(size_t s=0;s+1<g.size();s++){A l,h;arb_set_d(l.a,g[s]);arb_set_d(h.a,g[s+1]);o=o+densW(rho,t,m,kap*H,kap,hull(l,h))*(h-l);}(void)kd;A pr=pi()/(2*kap);o=low(o);o=o*(0<o?low(pr):up(pr));}
   A v0=low(o+pi()*t);check(arb_is_finite(v0.a),"non-finite density");if(v0<worst)worst=v0;}
   A v=worst;if(best<v){best=v;hb=hh;}}
  char buf[160];snprintf(buf,160,"%d %d %d %.6f %d %.4f",i,im,it,arf_get_d(arb_midref(best.a),ARF_RND_DOWN)-1e-6,hb,-hs[0].first);out[id]=buf;puts(buf);fflush(stdout);});
 printf("kappa edges:");for(auto&k:ke)printf(" %.15g",arf_get_d(arb_midref(k.a),ARF_RND_NEAR));puts("");
}
