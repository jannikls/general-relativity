// Separated spin-two equations and continuous contour verification.
#include <flint/arb_poly.h>
#include <algorithm>
#include <grproof/arb_core.hpp>
#include <sstream>
#include <fstream>
// Two-ended analytic continuation, physical radius matched to 1/r at 1.
#include <flint/acb.h>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
void need(bool ok,const char* why){if(!ok)throw runtime_error(why);}
slong prec=1280;
bool transfer=true;
double target=1e-280;
struct Ball{
 acb_t x;
 Ball(double a=0,double b=0){acb_init(x);acb_set_d_d(x,a,b);}
 explicit Ball(string s):Ball(){need(!arb_set_str(acb_realref(x),s.c_str(),prec),"decimal");}
 Ball(const Ball& b):Ball(){acb_set(x,b.x);}
 Ball& operator=(const Ball& b){acb_set(x,b.x);return *this;}
 Ball(Ball&& b) noexcept:Ball(){acb_swap(x,b.x);}
 ~Ball(){acb_clear(x);}
};
#define BIN(OP,F) Ball operator OP(const Ball&a,const Ball&b){Ball c; F(c.x,a.x,b.x,prec);return c;}
BIN(+,acb_add) BIN(-,acb_sub) BIN(*,acb_mul) BIN(/,acb_div)
Ball operator-(const Ball&a){Ball b;acb_neg(b.x,a.x);return b;}
Ball radical(const Ball&a){need(arb_is_positive(acb_realref(a.x)),"root branch");Ball b;acb_sqrt(b.x,a.x,prec);return b;}
double hi(const Ball&a){mag_t g;mag_init(g);acb_get_mag(g,a.x);double v=mag_get_d(g);mag_clear(g);need(isfinite(v),"nonfinite");return v;}
double lo(const Ball&a){mag_t g;mag_init(g);acb_get_mag_lower(g,a.x);double v=mag_get_d(g);mag_clear(g);return v;}
template<class T> T sq(T a){return a*a;}
template<class T> struct Poly{
 array<T,10> c{};
 Poly(initializer_list<T> l={}){need(l.size()<=10,"degree");copy(l.begin(),l.end(),c.begin());}
 T at(int i)const{return i<0||i>=10?T(0):c[i];}
 Poly deriv()const{Poly r;for(int i=1;i<10;++i)r.c[i-1]=c[i]*double(i);return r;}
 Poly shift(T x)const{Poly r=*this;for(int k=8;k>=0;--k)for(int j=k;j<9;++j)r.c[j]=r.c[j]+x*r.c[j+1];return r;}
 Poly operator+(const Poly& b)const{Poly r;for(int i=0;i<10;++i)r.c[i]=c[i]+b.c[i];return r;}
 Poly operator*(const Poly& b)const{Poly r;for(int i=0;i<10;++i)for(int j=0;j+i<10;++j)r.c[i+j]=r.c[i+j]+c[i]*b.c[j];return r;}
};
template<class T> using Pair=array<T,2>;
template<class T> struct Eq{
 Poly<T> p,q,v;
 // ind=2 ordinary, 1 simple vanishing p, 0 double vanishing p
 Pair<T> run(T start,T end,int ind,double rho,Pair<T> y)const{
 T x=start, first_abs=1;
 for(int step=0;step<250;++step){
  auto P=p.shift(x),Q=q.shift(x),V=v.shift(x);
  int d=step?2:ind,k=2-d; double r=step?0:rho;
  // n-th equation, coefficient at lag j is a n^2 + b n + c
  array<T,10> a,b,c;
  for(int j=0;j<10;j++){
   double t=r-j; a[j]=P.at(j+k);
   b[j]=a[j]*(2*t-1)+Q.at(j+k-1);
   c[j]=a[j]*(t*(t-1))+Q.at(j+k-1)*t+V.at(j+k-2);
  }
  // For n>=128 certify sum of lag bounds weighted by (1.25 h)^j < diagonal.
  double den=lo(a[0])-hi(b[0])/128-hi(c[0])/16384;
  if(d!=2 && step==0){
   {Ball ratio=b[0]/a[0];if(arb_is_positive(acb_realref(ratio.x)))den=lo(a[0])-hi(c[0])/16384;}
  }
  need(den>0,"diagonal");
  double H=hi(end-x); int cuts=0;
  for(;;){
   double total=0;
   for(int j=9;j>0;--j)total=(total+hi(a[j])+hi(b[j])/128+hi(c[j])/16384)*1.25*H;
   if(total<0.90*den)break;
   H*=0.75;need(++cuts<120,"step");
  }
  T h=(end-x);for(int i=0;i<cuts;i++)h=h*0.75;
  if(!step && ind==0)first_abs=h*(end-start);
  T powh=1;
  for(int j=1;j<10;++j){
   powh=powh*h;a[j]=a[j]*powh;b[j]=b[j]*powh;c[j]=c[j]*powh;
  }
  if constexpr(is_same_v<T,Ball>){
   // independent ball proof of strict contraction, no rounded double decisions
   Ball total,bot;
   auto norm=[](const Ball& z){Ball w;acb_abs(acb_realref(w.x),z.x,prec);return w;};
   bot=norm(a[0])-norm(b[0])/128-norm(c[0])/16384;
   if(d!=2&&step==0){Ball ratio=b[0]/a[0];if(arb_is_positive(acb_realref(ratio.x)))bot=norm(a[0])-norm(c[0])/16384;}
   for(int j=9;j>0;--j)total=(total+norm(a[j])+norm(b[j])/128+norm(c[j])/16384)*1.25;
   need(arb_gt(acb_realref(bot.x),acb_realref(total.x)),"tail proof");
  }
  auto propagate=[&](Pair<T> initial)->Pair<T>{
  array<T,10> z{}; z[0]=initial[0];z[1]=initial[1]*h;
  T sum=z[0],ds=0;
  if(d==2){sum=sum+z[1];ds=z[1];}
  int first=d==2?2:1;
  for(int n=first;;n++){
   T v0=0;
   for(int j=1;j<=min(n,9);++j)v0=v0+(a[j]*double(n*n)+b[j]*double(n)+c[j])*z[(n-j)%10];
   T diag=a[0]*double(n*n)+b[0]*double(n)+c[0];
   T t=-v0/diag;
   z[n%10]=t;sum=sum+t;ds=ds+t*double(n);
   if(n>=128 && n%16==0){
    double e=0;for(auto& u:z)e=max(e,hi(u));
    if(e<target||n>=4096){
     Ball err;
     for(auto& u:z){Ball w;acb_abs(acb_realref(w.x),u.x,prec);err=err+w;}
     auto widen=[&](Ball& w,const Ball& factor){Ball g=err*factor;acb_add_error_arb(w.x,acb_realref(g.x));};
     widen(sum,4);widen(ds,4*n+20);break;
    }
   }
  }
  return {sum,(ds+sum*r)/h};
  };
  if(transfer && d==2 && is_same_v<T,Ball>){
   auto l=propagate({1,0}),b1=propagate({0,1});
   y={l[0]*y[0]+b1[0]*y[1],l[1]*y[0]+b1[1]*y[1]};
  }else y=propagate(y); // omit nonzero common power h^rho
  if(!cuts){
    if(ind==0){
     T z=T(1);for(int i=0;i<2*rho;i++)z=z*first_abs;
     if(rho>0){z=radical(z);y={y[0]*z,y[1]*z};}
    }
    return y;
   }
  x=x+h;
 }
 throw runtime_error("too many steps");
 }
};
template<class T> Pair<T> equations(int kind,int m,T R,T a,T freq,T l,bool angular=true){
 // -1 gravitational scalar, +1 gravitational vector
 using P=Poly<T>; T I(0,1),X=1.-a*a,b=1.+a*a,w=freq-a*double(m),j=X*double(m)-a*w;
 T M=(R*R+a*a)*(1.+R*R)/(2.*R);
 double g=kind!=0?1:0,s=-2*g;
 P B{1,0,-b,0,a*a},U{-j,0,-a*w},F=U+B.deriv()*P{s/2};
 Eq<T> ang{B*B,B*B.deriv(),F*F*P{-1} + B*(U.deriv()*P{2*s}+B.deriv().deriv()*P{1.5*g}+P{l+b*g})};
 T fa=0;
 if(angular){
 auto left=ang.run(-1,0,0,abs(m-s)/2,{1,0});
 auto right=ang.run(1,0,0,abs(m+s)/2,{1,0});
 fa=left[0]*right[1]-right[0]*left[1];
 }
 P D{a*a,-2.*M,b,0,1},T0{-I*a*j,0,I*w};
 Eq<T> rad{D,D.deriv()*P{1+2*g}+T0*P{-2},T0.deriv()*P{-1-4*g}+D.deriv().deriv()*P{2.5*g}+P{-l-b*g}};
 auto hor=rad.run(R,1,1,0,{1,0});
 Pair<T> inf;
  T N=2.*a*a*(l-6.)-8.*(l+1.)*w*w+8.*sq(w*w)+l*(l+2.)-4.*a*w*(5.*j+2.*a*w);
  T E=4.*sq(a*a*(l-6.))+sq(l*(l+2.))+48.*(l+6.)*a*a*a*w*j+8.*l*(5.*l+6.)*j*w*a+
       4.*a*a*(l*(-12.+(l-4.)*l+24.*j*j)+12.*w*w*(2.*l+3.*j*j));
  T Z=4.*(2.*a*double(m)*X+w*(2.+l-2.*w*w));
  T beta=(N+double(kind)*radical(E))/Z;
  Eq<T> out{{1,0,b,-2.*M,a*a},{2.*I*w,6.*b,-18.*M-2.*I*a*j,12.*a*a},
            {4.*b-l,-30.*M-10.*I*a*j,30.*a*a}};
  inf=out.run(0,1,2,0,{1,I*(beta-w)});
 T fr=hor[0]*(inf[1]+(3.+2*g)*inf[0])+hor[1]*inf[0];
 return {fa,fr};
}
template<class T> Pair<T> solve(Pair<T> a,Pair<T> b,Pair<T> v){
 T d=a[0]*b[1]-a[1]*b[0];
 return {(v[0]*b[1]-v[1]*b[0])/d,(a[0]*v[1]-a[1]*v[0])/d};
}
template<class T> Pair<T> sub(Pair<T> a,Pair<T> b,T h){return {(a[0]-b[0])/h,(a[1]-b[1])/h};}
using B=Ball;
using Pt=array<B,4>;
using V=Pair<B>;
B re(const B&v){B b;arb_set(acb_realref(b.x),acb_realref(v.x));return b;}
B im(const B&v){B b;arb_set(acb_realref(b.x),acb_imagref(v.x));return b;}
bool pos(const B&v){return arb_is_positive(acb_realref(v.x));}
void error(B&v,const B&e){acb_add_error_arb(v.x,acb_realref(e.x));}
B sizeB(const B&v){B b;acb_abs(acb_realref(b.x),v.x,prec);return b;}
B ten(int n){return B("1e"+to_string(n));}
string interval(B x,int digits){
 grproof::Arb y;
 arb_set(y.v,acb_realref(x.x));
 return y.canonical(digits);
}
// Upper bounds C N^(p/2), N >= 2^FLOOR.  A sum is promoted to the
// larger power, paying the exact worst-case factor at the finite floor.
namespace uniform {
constexpr int FLOOR=80;
using grproof::Arb;
Arb shift(Arb a,long b){arb_mul_2exp_si(a.v,a.v,b);return a;}
struct U {
 Arb c;
 long p;
 U(long a):c(a),p(0){need(a>=0,"negative upper bound");}
 U(Arb a,long b):c(a),p(b){}
 U operator*(const U& b)const{return {c*b.c,p+b.p};}
 U operator+(const U& b)const{
   if(p<b.p)return b+*this;
   return {c+shift(b.c,(FLOOR/2)*(b.p-p)),p};
 }
};
U operator*(long a,const U& b){return b*U(a);}
U operator+(long a,const U& b){return b+U(a);}
U D(long i,long j=0){return U(shift(1,i),2*j);}
int checks=0,terms=0;
void lt(U a,U b,const char* why){
 need(a.p<=b.p && shift(a.c,(FLOOR/2)*(a.p-b.p))<b.c,why);
 ++checks;
}
struct Stream {
 ifstream in{"coefficients.txt"};
 U eval(string key, vector<U> r){
  string label; int n,count;
  need(bool(in>>label>>n>>count)&&label==key&&int(r.size())==n&&count>0,"polynomial header");
  U v(0); bool first=true;
  for(int j=0;j<count;j++){
    long num,den;
    need(bool(in>>num>>den)&&den>0,"coefficient");
    U t(Arb(abs(num))/Arb(den),0);
    for(const auto& x:r){
      int d;need(bool(in>>d)&&d>=0&&d<=16,"term");
      for(int k=0;k<d;++k)t=t*x;
    }
    v=first?t:v+t;first=false;++terms;
  }
  return v;
 }
};
void certificate(){
 grproof::Precision bits(384);
 Stream file;
 U N=D(0,1),inv=D(0,-1),isqrt(Arb(1),-1),G=D(10);
 // Tube radius 1/8, radii N and N^2/1024 in the spectral variables.
 U Y=256,T=16*N,L=2*N*N;
 vector<U> jets{L,48,192,224,112,14,T,T,4*N};
 U d=file.eval("d",jets),cr=file.eval("Cr",jets);
 U r=file.eval("R",jets),s=file.eval("S",jets);
 U an=file.eval("alpha",jets),bn=file.eval("beta",jets);
 U il=1024*inv*inv,id=2*il*il;
 lt(2*d*il*il,1,"d invertible");
 lt(2*cr*il*il*il*il,1,"square-root disk");
 U c=(r*id+cr*il*il)*id,h=s*id*id;
 U alpha=an*id,beta=bn*id,Q=T*T+Y*(L+Y+alpha);
 lt(2*c,1,"nonzero c");
 lt(alpha,N,"alpha");
 lt(beta,1,"beta");
 vector<U> inputs{Y,Y,c,h,16*c,16*h,512*c,512*h,16*beta,beta,Q,16*Q};
 U E=file.eval("E",inputs),J=file.eval("J",inputs),Jp=file.eval("Jp",inputs);
 lt(2*J,1,"gauge determinant");lt(Jp,1,"gauge derivative");
 U mu=2*(d*id+J),Vp=Y+alpha+2*E;
 lt(4*mu,1,"mu-1"); lt(Vp,N,"potential");
 // Divide out c separately in each of the two boundary matrices.
 U H=2*(N*h+(16*c+h*8*N*N)*inv+16*h+beta*h);
 lt(H,1,"projective jet transform");
 U leading=24,raw=(36+24*N)*inv*inv*inv+4*inv*inv;
 U err=raw+2*H*(leading+raw);
 U ecoef=8*err*(2*leading+err);
 U slope=2*ecoef*il*il*N*N*N*N;
 lt(4*slope,1,"two chart Rouche");
 U imag=2*inv+2048*inv*inv*5*N;
 lt(2*G*inv,1,"w disk");lt(2*G*5*N*il,1,"Lambda disk");
 lt(imag,10243*inv,"imaginary part");
 // Angular derivative and positive shifted density.
 lt(4*N+24,5*N,"angular derivative");
 lt(D(-10,2)+5*D(-14,2)+D(-11,2),D(-9,2),"small m and shift");
 lt(512*36*D(28),N,"quadratic margin");
 U invZ=512*inv,invS=23*isqrt;
 // (|delta|+gamma) <= 12 sqrt(Z) cancels the 1/sqrt(Z) loss.
 U ratio=(53+10*invZ)*3*N+276*N;
 U deltaG=2*N+G;
 U bulk=(10+2*Vp*(1+2*N*imag))*invZ+
       mu*imag*(ratio+deltaG*Vp*invZ);
 lt(8*bulk,1,"signed potential error");
 lt(8*mu*(1+deltaG*imag),1,"signed gradient error");
 U rootZ=8*N;
 U potential=rootZ+(10+Vp)*invS+23*N+52*rootZ;
 lt(potential,500*N,"potential trace estimate");
 U second=2*potential+2*Y+32*mu;
 // Balance value and gradient terms on the boundary interval.
 // With length 16/sqrt(N), cost <= (64+64)/sqrt(N).
 U trace0=128*isqrt;
 U trace1=4*N+4*inv*second*second;
 U boundary=2*slope+2*N*(mu*imag*slope+2*imag*slope);
 lt(8*boundary*N*trace0,1,"direct trace");
 lt(8*boundary*inv*trace1,1,"inverse trace");
 // Small separation. eta <= 9/16, |n| >= N/2, |k| >= 7N/16.
 U small=D(-9,2)+8*N+20+G*G;
 lt(small,D(-8,2),"angular mismatch");
 lt(small,D(-9,2)+D(-16,2),"kinetic bound");
 lt(4+3*D(-6,1),D(-4,1),"one sided mismatch");
 lt(small,9*D(-12,2),"angular square");
 lt(9*D(-7,1)+8,5*D(-6,1),"angular derivative in small chart");
 lt(9*5,56,"signed phase");
 U lam=D(-9,2)+5*N*G;
 lt(lam,D(-9,2)+D(-16,2),"complex separation");
 // p=k sqrt(1-Y Lambda/k^2) on a 1/1024 tube.
 lt(4*D(-10,1)+16*G,D(-5,1),"k variation");
 lt(9+256*D(-10),10,"Y variation");
 lt(8*10*lam,169*D(-10,2),"phase branch");
 lt(8*9*lam,49*D(-8,2),"real-interval branch");
 // |p| >= 0.93|k|, |p+k| >= 1.93|k| (tube too).
 lt(93*93*8,7*10000,"root margin");
 lt(3*Y,D(-4,1),"b divisors");
 U pp=(16*N*16*N+Y*lam)*3*inv;
 U b1=2*inv*(pp+4*16*N+2*Y*lam*2*inv+3*Y);
 lt(b1,2048,"first transport");
 U b2=2*inv*(2048*b1+b1*b1);
 lt(2*10*b1+2*Y,D(-3,1),"second denominator");
 lt(b2,D(26,-1),"second transport");
 U defect=4096*b2+10*b2*b2;
 lt(defect,D(40,-1),"defect");
 // |k'| relative to |k|, |Y'| coefficient, remainder, after division.
 // Bound the gamma A' term by 4G.
 lt(3*Y*32,D(0,1),"real denominator");
 lt(100+4*93,3*175*U(Arb(93)/100,0),"transport k coefficient");
 lt((U(Arb(100)/186,0)+U(Arb(200)/193,0))*lam,
    U(Arb(3)/100,0)*U(Arb(175)/100,0)*49*D(-8,2),"transport Y coefficient");
 lt(4*G*3+3*Y+10*b2*N,D(-12,1),"transport remainder");
 Arb logratio;arb_log(logratio.v,(Arb(48)/7).v,384);
 lt(3*U(logratio,0)+U(Arb(54)/100,0)+1*D(-8),7,"transport integral");
 Arb growth;arb_exp(growth.v,Arb(14).v,384);
 lt(U(growth,0),D(21),"kernel exponential");
 U smallerr=D(21)*100*81*defect*4;
 lt(8*smallerr,1,"Volterra absorption");
 lt(8*(10*b1+100*b2+2*smallerr),N,"boundary sign");
 // Common endpoint radii and strip. CW, WW, VW also evaluated on tiles.
 U ep=file.eval("endpoint",{Y,Y,Y,Y,T,T,T,32*N,L,2,1,1});
 lt(6*ep*4*D(-48,-2),1,"Frobenius tails");
 vector<U> geom{1,1,4,1};
 lt(2*file.eval("CW",geom),256,"global drift");
 lt(4*file.eval("WW",geom),256,"global W");
 lt(4*file.eval("VW",geom),D(18),"global V");
 string extra;need(!(file.in>>extra),"extra terms");
 // Stronger bounds C <= 60, W <= 9, |V| <= 2^14 on every geometry tile.
 U ig=D(-10),source=24,shear=6;
 U xx=120+D(14)*ig+4*72*ig+source+4*18*ig;
 lt(xx,7*D(-5)*G,"time current");lt(source+shear,G,"angular current");
 lt(shear+4*18*ig,G,"radial current");
 lt(5*G*N,N*N,"imaginary separation faces");
 lt(8*N+20+G*G,N*N,"negative real separation face");
 lt(5*G+10,N,"real separation faces");
 // Base degree: enlarge to N^3, flatten lambda, shrink to height 12.
 Arb ex;arb_exp(ex.v,(Arb(1)/4).v,384);
 lt(5*U(ex,0),7,"Jost Volterra bound");
 lt((12+3)*7,(72-2)*3,"outer Robin");
 arb_exp(ex.v,(Arb(3)/2).v,384);
 lt(U(ex,0),5,"Jost derivative bound");
 cout<<"U terms="<<terms<<" inequalities="<<checks<<" N=2^"<<FLOOR<<" gamma=1024\n";
}
} // namespace uniform
namespace winding {
constexpr int mesh=4096;
using V=Pair<B>;
V jost(B w){
 using P=Poly<B>;
 P Y{0,4,-5,2};
 B I(0,1);
 Eq<B> ode{Y,Y.deriv()+P{-2*I*w},P{0,-6}};
 auto h=ode.run(0,1,1,0,{1,0});
 B slope=I*w-1.5+w*w/2;
 B rot(1,2);
 return {rot*h[0],rot*(slope*h[0]-h[1])};
}
B pt(int i){ // mesh intervals per length 12, counterclockwise
 if(i<=2*mesh)return B(-12+12.*i/mesh);
 if(i<=3*mesh)return B(12,12.*(i-2*mesh)/mesh);
 if(i<=5*mesh)return B(12-12.*(i-3*mesh)/mesh,12);
 return B(-12,12-12.*(i-5*mesh)/mesh);
}
struct Count {int n=0,d=0,r=0;};
void edge(B l,B r,const V& left,const V& right,int depth,Count& c){
 B mid=(l+r)/2;
 auto center=jost(mid);
 B radius=sizeB(l-r)/2, limit=sizeB(mid)+radius;
 B cost=5*(1+limit)+8*(limit+1.5+sq(limit)/2)+39;
 V tube=center;
 error(tube[0],3*8*radius);
 error(tube[1],3*cost*radius);
 int jumps[2]={};
 for(int j:{0,1}){
    auto z=tube[j];
    bool good=acb_is_finite(z.x)&&!acb_contains_zero(z.x);
    if(good&&arb_contains_zero(acb_imagref(z.x))&&pos(re(z))){
      auto a=im(left[j]),b=im(right[j]);
      good=acb_is_finite(a.x)&&acb_is_finite(b.x)&&!acb_contains_zero(a.x)&&!acb_contains_zero(b.x);
      jumps[j]=int(pos(b))-int(pos(a));
    }
    if(!good){
       need(depth<18,"winding depth");
       edge(l,mid,left,center,depth+1,c);edge(mid,r,center,right,depth+1,c);return;
    }
 }
 c.n++;c.d+=jumps[0];c.r+=jumps[1];
}
void run(int i){
 prec=192;target=1e-28;
 B l=pt(i),r=pt(i+1);
 auto a=jost(l),b=jost(r);
 Count c;
 edge(l,r,a,b,0,c);
 cout<<"W "<<i<<" "<<c.n<<" "<<c.d<<" "<<c.r<<"\n";
}
}
void isolate(int id){
 prec=2048;target=1e-300;
 ifstream in("seeds.txt");
 string line;
 for(int i=0;i<=id;i++) need(bool(getline(in,line)),"missing seed");
 istringstream row(line);
 int k,m; string r,s,f,g,l,h;
 need(bool(row>>k>>m>>r>>s>>f>>g>>l>>h),"row");
 need(abs(k)==1&&m>=32&&m<=64&&r==".2"&&(s==".04"||s==".02"),"seed range");
 B I(0,1),R(r),a(s),freq=B(f)+I*B(g),lam=B(l)+I*B(h);
 auto F=[&](B x,B y){return equations(k,m,R,a,x,y);};
 B rad=ten(-193),rho=ten(-8),step=ten(-98);
 B v=freq,t=lam;error(v,rho);error(t,rho);
 auto wide=F(v,t);
 V center=F(freq,lam);
 V col[2];
 for(int j=0;j<2;j++){
   B dx=j?B(0):step,dy=j?step:B(0);
   auto p=F(freq+dx,lam+dy),q=F(freq-dx,lam-dy);
   col[j]=sub(p,q,2*step);
   for(int i=0;i<2;i++){
    B C=sizeB(wide[i]);
    error(col[j][i],C*(2*sq(step/rho)/rho+64*rad/sq(rho)));
   }
 }
 B det=col[0][0]*col[1][1]-col[1][0]*col[0][1];
 need(!acb_contains_zero(det.x)&&acb_is_finite(det.x),"Newton matrix");
 auto correction=solve(col[0],col[1],center);
 for(auto &c:correction) need(pos(rad-sizeB(c)),"Newton inclusion");
 error(freq,rad);error(lam,rad);
 B u=re(freq),d=-im(freq),w=freq-m*a,j=m*(1-a*a)-a*w;
 B M=(R*R+a*a)*(1+R*R)/(2*R);
 B E=4*sq(a*a*(lam-6))+sq(lam*(lam+2))+48*(lam+6)*a*a*a*w*j+8*lam*(5*lam+6)*j*w*a+
       4*a*a*(lam*(-12+(lam-4)*lam+24*j*j)+12*w*w*(2*lam+3*j*j));
 B gap=(1-a*a)*((m+1)*(m+2)-2)+a*a*(m*m-2)-2*a*u*(m+2);
 B eps=d*(2*a*(m+2)+a*a*(2*(u+2*a)+d));
 need(pos(gap-re(lam)-3*eps)&&pos(re(E))&&pos(re(E+144*sq(M*w))),"angular label or Starobinsky");
 need(pos(u-m)&&pos(d-ten(-155))&&pos(B(1)-d),"frequency signs");
 cout<<"Q "<<id<<" "<<k<<" "<<m<<" "<<s<<" "<<interval(u,48)<<" "<<interval(d,190)
     <<" "<<interval(re(lam),48)<<" "<<interval(im(lam),190)<<"\n";
}
namespace geometry {
using grproof::Arb;
Arb range(Arb a,Arb b){return hull(a,b);}
void tile(int id){
 grproof::Precision bits(192);
 int i=id/64,j=id%64;
 auto radius=[](int t){return Arb(64+3*t)/128;};
 auto cap=[&](int t){return 4*sq(radius(t))>3?Arb(3)/4:sq(radius(t));};
 Arb R=range(radius(i),radius(i+1));
 Arb a=range(cap(i)*j/64,cap(i+1)*(j+1)/64);
 Arb q=R*R,y=a*a/q,Xi=1-a*a,b=1+a*a;
 Arb d=sq(q-a)/((q+a*a)*(1+q));
 Arb l=q*sq(1+a)/((q+a*a)*(1+q));
 // Current compactification. Remove apparent singularities at x=0.
 for(int t=0;t<32;t++){
    Arb x=range(Arb(t)/32,Arb(t+1)/32),A=1+y*x*x;
    Arb W=(1-x)*(q*(1+x+x*x)+(b-y*x)*x*x)/sq(A);
    Arb cx=-2*Xi/A+(1+y)*(1+q)*x*(3-y*x*x)/sq(A);
    Arb h=-Xi/A+(1+y)*(1+q)*x/sq(A);
    for(int u2:{0,1}){
       Arb V=18*W*(h+q*y*u2)-sq(x*cx)-9*cx*W-y*W*W;
       need(abs(V/q)<16384,"V tile");
    }
    need(abs(x*cx/R)<60&&abs(W/q)<9,"current tile");
 }
 // Parameter-ball integration, with monotonic enclosure of t^2/(d+l t^2).
 Arb dl=lower(d);if(!(dl>0))dl=0;
 Arb dh=upper(d),ll=lower(l),lh=upper(l);
 need(ll>0&&Xi>0,"action domain");
 Arb sum=0;
 for(int k=0;k<256;k++){
    Arb t0=Arb(k)/256,t1=Arb(k+1)/256;
    Arb u=range(1-sq(t1),1-sq(t0)),x=l*u;
    Arb r=range(k==0?Arb(0):sq(t0)/(dh+lh*sq(t0)),sq(t1)/(dl+ll*sq(t1)));
    Arb C=q*(1+x+x*x)+(b-y*x)*x*x;
    need(C>0,"denominator");
    sum=sum+r*u/C;
 }
 Arb c=4*Xi*sq(l)*sum/256;
 need(c>0,"positive action");
 cout<<"G "<<id<<" "<<c.canonical(9)<<"\n";
}
struct Integral {
 using P=Poly<Arb>;
 Arb q,a,l,d,y;
 bool atHR;
 int cells=0;
 Arb integrate(Arb mid,Arb half,int depth){
    P t{mid,half},one{1},u=one+t*t*P{-1},x=P{l}*u;
    P den=P{q}*(one+x+x*x)+(P{1+a*a}+P{-y}*x)*x*x;
    P num=u;
    if(!atHR){den=den*(P{d}+P{l}*t*t);num=num*t*t;}
    Arb cost=0,top=0;
    for(int j=9;j>=1;j--)cost=2*(cost+abs(den.c[j]));
    for(int j=9;j>=0;j--)top=2*top+abs(num.c[j]);
    Arb bot=den.c[0]-cost;
    if(!(bot>0)){
       need(depth<32,"quadrature depth");
       return integrate(mid-half/2,half/2,depth+1)+integrate(mid+half/2,half/2,depth+1);
    }
    ++cells;
    constexpr int n=192;
    array<Arb,10> coeff{};
    Arb sum=0;
    for(int j=0;j<n;j++){
       Arb v=num.at(j);
       for(int h=1;h<=min(j,8);h++)v=v-den.c[h]*coeff[(j-h)%10];
       coeff[j%10]=v/den.c[0];
       if(j%2==0)sum=sum+2*coeff[j%10]/(j+1);
    }
    Arb tail=uniform::shift(top/bot,2-n);
    arb_add_error(sum.v,tail.v);
    return half*sum;
 }
};
void point(int id){
 grproof::Precision bits(384);
 // Includes the two R=1/5 root geometries, followed by a 33 by 33 grid.
 int i=id<2?-1:(id-2)/33,j=id<2?id:(id-2)%33;
 Arb R=i<0?Arb(1)/5:Arb(32+3*i)/64,q=R*R;
 Arb a=i<0?Arb(j+1)/50:(4*q>3?Arb(3)/4:q)*j/32;
 bool eq=(i<0?j==1:(4*q<3&&j==32));
 Arb l=q*sq(1+a)/((q+a*a)*(1+q)),d=sq(q-a)/((q+a*a)*(1+q));
 need(eq?((q-a).contains_zero()&&(l-1).contains_zero()):d>0,"threshold flag");
 Integral f{q,a,l,d,a*a/q,eq};
 Arb ans=4*(1-a*a)*sq(l)*f.integrate(Arb(1)/2,Arb(1)/2,0);
 need(ans>0&&arb_rel_accuracy_bits(ans.v)>145,"action precision");
 cout<<"A "<<id<<" "<<f.cells<<" "<<ans.canonical(40)<<"\n";
}
} // namespace geometry
int main(int argc,char**argv){
 try{
   need(argc==2,"job index");
   int job=stoi(argv[1]);
   need(job>=-1&&job<256,"job range");
   if(job<=0)uniform::certificate();
   if(job<0){
     geometry::tile(63);geometry::point(1);winding::run(4096);
   }else{
     if(job<36)isolate(job);
     for(int i=job;i<4096;i+=256)geometry::tile(i);
     for(int i=job;i<1091;i+=256)geometry::point(i);
     for(int i=job;i<6*winding::mesh;i+=256)winding::run(i);
   }
 }catch(const exception &e){cerr<<e.what()<<endl;return 1;}
 flint_cleanup_master();
}
