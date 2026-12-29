// Prograde via modified spiral and adaptive subdivision.
// Complex radial multiplier on two logarithmic spirals.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using A=Arb;using Z=Acb;
namespace {
const Z I(0,1);
struct Jet{Z a,b,c; // through quadratic Taylor coefficient
 Jet(Z x=0,Z y=0,Z z=0):a(x),b(y),c(z){}
 Jet(A x):a(x){}
 Jet(int x):a(x){}
};
Jet operator+(Jet x,Jet y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
Jet operator-(Jet x,Jet y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
Jet operator*(Jet x,Jet y){return {x.a*y.a,x.b*y.a+x.a*y.b,x.c*y.a+x.b*y.b+x.a*y.c};}
Jet operator/(Jet x,Jet y){Z a=x.a/y.a,b=(x.b-a*y.b)/y.a;return {a,b,(x.c-a*y.c-b*y.b)/y.a};}
Jet phase(Jet p,Z value){
 return {value,I*p.b*value,(I*p.c-p.b*p.b/2)*value};
}
Z cis(A x){
 Z a;arb_sin_cos(acb_imagref(a.v),acb_realref(a.v),x.v,precision);return a;
}
A ln(A x){A a;arb_log(a.v,x.v,precision);return a;}
A sq(A x){A a;arb_sqr(a.v,x.v,precision);return a;}
struct Model {
 A b=A(63)/64,d=-4-b,H=d*d-4*b-3;
 A aa=hull(0,A(".19")),L=1/(aa+H),M0=-(3*b+d*(4*b+3))/2,Q0=-3*b*d,M=L*M0,Q=L*Q0;
 A rot,sh,klow,rho,tau;
 bool high;
 A a=A(11)/50,peak,h,u,e;
 Z P{a,1};
 Model(int j,A shift):rot(aa-shift),sh(shift),h(j?-A(1)/3:A(-1)){
   // f/L independent of aa
   auto f=[&](A x){return Q0*(x+1)*(x+1/b)*(x+A(1)/3)*(x+1/d);};
   auto station=[&](A x){
     return 2*x*(H+x*(3*M0+2*Q0*x))-f(x)*4*sh*x/(1+sh*x*x);
   };
   A x=-A(83)/100,y=-A(57)/100;
   for(int t=0;t<25;t++){
     A z=(x+y)/2,w=station(z);
     if(w>0)x=z;else if(w<0)y=z;else {
       A v=(x+z)/2,u=(y+z)/2;
       if(station(v)>0)x=v;
       if(station(u)<0)y=u;
     }
   }
   require(station(x)>0&&station(y)<0,"fixed bracket");
   peak=hull(x,y);e=a*(1+a*a);
   u=peak-h;
   high=sh<-A(".59");
   klow=high?lower(sq(sh)/A(".19")):A(0);
   rho=j?A(0):A(".035");
   tau=upper((1+sh)/A(".03"));if(tau>8)tau=8;
   require(tau>0&&peak>-A(83)/100&&peak<-A(57)/100&&Q>0&&e>0&&(a+e+rho)*A(".1")>8*A(28)/10000,"peak");
   if(!j){A v=(1/b-1)/u;require(v>0&&v<1&&abs((a+e+rho)*ln(v)+(e+rho)*(1-v)+rho*sq(1-v)/2)<3,"homotopy");}

 }
 bool quad(A x,A y,A z,A left,A right,int depth=0){
   A p=x+left*(y+left*z),q=x+right*(y+right*z),r=x+(left+right)*y/2+left*right*z;
   if(p>0&&q>0&&r>0)return true;
   if(depth==3||!(p>0&&q>0))return false;
   A midpt=(left+right)/2;
   return quad(x,y,z,left,midpt,depth+1)&&quad(x,y,z,midpt,right,depth+1);
 }
 A C0,C1;
 bool test(A w,bool near,bool tail) {
   Jet v(w,near?1:0),b1=Jet(a)+(Jet(e)+Jet(rho)*(1-v))*(1-v);
   Jet l(tail?A(0):ln(w),near?1/w:A(0),near?-1/(2*w*w):A(0));
   Jet p=Jet(a)*l+Jet(e)*(l+(1-v))+Jet(rho)*(l+(1-v)+(1-v)*(1-v)/2);
   Jet E=phase(p,tail?Z(hull(A(-1),A(1)),hull(A(-1),A(1))):cis(p.a.re()));
   Jet Y=Jet(h)+Jet(u)*v*E,D=E*(1+Jet(I)*b1);
   Jet prod=Jet(u*Q0)*(Y+Jet(1/b))*(Y+Jet(1/d))*(Y+Jet(h<-A(1)/2?A(1)/3:A(1)));
   Jet J0=(1+Jet(I)*b1)/prod,J=J0/Jet(L); // w dX/dy
   Jet W=Jet(hull(0,A(".01"))-2*L)/(Y*Y)-Jet(2*M)*Y-Jet(2*Q)*Y*Y;
   Jet T=v*D;
   Jet realShift=1+Jet(sh)*Y*Y;
   Jet JJ=J0*realShift*realShift;
   Z mass=1+Z(aa/(1+aa))*(Y.a*Y.a-1);
   Z spin=Z(hull(A(".98"),A(1)))*rot;
   Z pol=Z(hull(A(0),A(1)))*aa;
   A A0=J.a.re()*a+J.a.im(),m=high?A(".27"):A(".4"),n=(high&&h<-A(".5"))?A(".35"):A(0);
   if(!(A0>0))return false;
   A base,ang;
   Z PD=Z(a-b1.a.re(),1+a*b1.a.re())*E.a;
   ang=w*PD.re();
   Z prod2=realShift.a*realShift.a*Z(prod.a.re(),-prod.a.im());
   base=-((a-b1.a.re())*prod2.re()-(1+a*b1.a.re())*prod2.im())/(L*sq(abs(prod.a)));
   A g=hull(0,A(28)/10000);
   A lin=-2*g*(P*(J.a*mass*realShift.a+w*D.a*(spin-pol)/(1+aa))).im()+m*w*(2*w-1)+n*w*(1-w)*(3*w-1);
   A quad0=(P*(J.a*mass*mass-w*D.a*pol/sq(1+aa))).re()*sq(g)+w*(P*D.a*W.a).re();
   A penalty=sq((m+n*(1-w))*u*w)*sq(abs(J.a))/A0;
   if(near){
     // Both zeroth and first coefficients vanish identically at w=1.
     C0=-(P*JJ.c).re()/L;C1=(P*T.c).re();
     return true;
   }
   if(integrate){
     if(angLow>0&&baseLow+klow*angLow>penalty&&lin>0&&lin+tau*quad0>0)return true;
     if(first)return false;
     if(lower(baseLow*sq(w-1))>lower(base))base=lower(baseLow*sq(w-1));
     if(lower(angLow*sq(w-1))>lower(ang))ang=lower(angLow*sq(w-1));
   }
   base=base-penalty*sq(w-1);
   if(!quad(base+1350*ang,lin,quad0,0,tau))return false;
   if(high)return quad(base+klow*ang,lin,quad0+A(".9")*ang,0,tau);
   require(tau>2,"small shift");
   return quad(base,lin,quad0,0,2)&&quad(base,lin,quad0+ang,2,tau);
 }
 int end(int n){
   A b0=0,b1=0,t0=0,t1=0;
   A step=A(1)/n;
   for(int i=1;i<=n/2;i++){
     A w=hull(1-i*step,1-(i-1)*step);
     require(test(w,true,false),"jet");
     A s0=lower(C0),s1=lower(C1);
     auto scaled=[&](A b,A t,A s){
       if(i==1)return s;
       A z=(i-1)*step;
       auto low=[&](A a,A b){return lower(hull(a,b));};
       return low(low(b/sq(z),(b+step*t/2)/(z*(z+step))),(b+step*(t+step*s))/sq(z+step));
     };
     baseLow=scaled(b0,t0,s0);
     angLow=scaled(b1,t1,s1);
     first=i==1;
     integrate=true;
     if(!test(w,false,false))throw std::runtime_error("integral w="+w.str()+" b="+baseLow.str()+" k="+angLow.str());
     b0=b0+step*(t0+step*s0);t0=t0+2*step*s0;
     b1=b1+step*(t1+step*s1);t1=t1+2*step*s1;
   }
   integrate=false;
   return n/2;
 }
 bool first=false,integrate=false;
 A baseLow,angLow;
 int split(A x,A y,int depth=0){
   try{
     if(test(hull(x,y),false,arb_is_zero(x.v)))return 1;
   }catch(const std::domain_error&){}
   if(depth>=30)throw std::runtime_error("unresolved w="+x.str(12)+" h="+h.str());
   A c=(x+y)/2;
   return split(x,c,depth+1)+split(c,y,depth+1);
 }
};
}

int cover(int j,A lo,A hi,int depth=0){
  try{
    Model geom(j,hull(lo,hi));
    int count=geom.end(lo<-A(".82")?4096:1024);return count+geom.split(0,A(1)/2);
  }catch(const std::exception& e){
    if(depth>=8)throw std::runtime_error("shift="+lo.str()+" "+e.what());
    A midpt=(lo+hi)/2;
    return cover(j,lo,midpt,depth+1)+cover(j,midpt,hi,depth+1);
  }
}
int main(int argc,char**argv){
 try{
   require(argc==3,"inputs");
   int j=std::stoi(argv[1]),i=std::stoi(argv[2]);
   require((j==0||j==1)&&0<=i&&i<55,"job");
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(256);
     int idx=8*i+int(k);
     int total=cover(j,A(idx-360)/400,A(idx-359)/400);
     flint_cleanup();return total;
   });
   std::cout<<j<<" "<<i;
   for(auto m:result)std::cout<<" "<<m;
   std::cout<<"\n";flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
