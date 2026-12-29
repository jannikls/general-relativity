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
 A b=A(63)/64,d=-4-b,L=1/(d*d-4*b-3),M=-L*(3*b+d*(4*b+3))/2,Q=-3*L*b*d;
 A peak=(-3*M+sqrt(9*M*M-8*Q))/(4*Q),a=A(11)/50,e=a*(1+a*a);
 A h,u;
 Z P{a,1};
 Model(int j):h(j?-A(1)/3:A(-1)),u(peak-h){
   require(peak>-1&&peak<-A(1)/3&&Q>0&&a>0,"peak");
   // Radius equals the distance to the extra root on the event spiral.
   if(!j){A v=(1/b-1)/u;require(v>0&&v<1&&abs((a+e)*ln(v)+e*(1-v))<2,"homotopy");}
 }
 bool quad(A x,A y,A z,A left,A right,int depth=0){
   A p=x+left*(y+left*z),q=x+right*(y+right*z),r=x+(left+right)*y/2+left*right*z;
   if(p>0&&q>0&&r>0)return true;
   if(depth==3||!(p>0&&q>0))return false;
   A midpt=(left+right)/2;
   return quad(x,y,z,left,midpt,depth+1)&&quad(x,y,z,midpt,right,depth+1);
 }
 bool test(A w,bool near,bool tail) {
   Jet v(w,near?1:0),b1=Jet(a)+Jet(e)*(1-v);
   Jet l(tail?A(0):ln(w),near?1/w:A(0),near?-1/(2*w*w):A(0));
   Jet p=Jet(a+e)*l+Jet(e)*(1-v);
   Jet E=phase(p,tail?Z(hull(A(-1),A(1)),hull(A(-1),A(1))):cis(p.a.re()));
   Jet Y=Jet(h)+Jet(u)*v*E,D=E*(1+Jet(I)*b1);
   Jet prod=Jet(u*Q)*(Y+Jet(1/b))*(Y+Jet(1/d))*(Y+Jet(h<-A(1)/2?A(1)/3:A(1)));
   Jet J=(1+Jet(I)*b1)/prod; // w dX/dy
   Jet W=Jet(hull(0,A(1)/100)-2*L)/(Y*Y)-Jet(2*M)*Y-Jet(2*Q)*Y*Y;
   A A0=J.a.re()*a+J.a.im(),m=A(3)/5;
   if(!(A0>0))return false;
   A base=-(P*J.a).re(),ang=(P*D.a).re()*w;
   A g=hull(0,A(28)/10000);
   A lin=-2*g*(P*J.a).im()+m*w*(2*w-1);
   A quad0=(P*J.a).re()*sq(g)+w*(P*D.a*W.a).re();
   A penalty=sq(m*u*w)*sq(abs(J.a))/A0;
   if(near){
     // Both zeroth and first coefficients vanish identically at w=1.
     A c=-(P*J.c).re()-penalty,k=(P*(v*D).c).re();
     return c>0&&k>0&&lin>0&&lin+12*quad0>0;
   }
   base=base-penalty*sq(w-1);
   // ell(ell+1)/t^2 <= 320. In the last subrange it is at least 2/t^2.
   return quad(base,lin,quad0,0,8)&&quad(base+320*ang,lin,quad0,0,12)&&
          quad(base,lin,quad0+2*ang,8,12);
 }
 int split(A x,A y,int depth=0){
   try{
     if(test(hull(x,y),arb_equal(y.v,A(1).v),arb_is_zero(x.v)))return 1;
   }catch(const std::domain_error&){}
   if(depth>=30)throw std::runtime_error("unresolved w="+x.str(12)+" h="+h.str());
   A c=(x+y)/2;
   return split(x,c,depth+1)+split(c,y,depth+1);
 }
};
}
int main(int argc,char**argv){
 try{
   int i=std::stoi(argv[1]);
   if(argc!=2||i<0||i>=64)throw std::runtime_error("shard");
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(160);
     int j=8*(i%32)+int(k);
     int n=Model(i/32).split(A(j)/256,A(j+1)/256);
     flint_cleanup();return n;
   });
   std::cout<<i;
   for(auto n:result)std::cout<<" "<<n;
   std::cout<<"\n";flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
