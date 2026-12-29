// Nonrotating radiative test with strict margins.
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

// RN-dS Kodama-Ishibashi radiative master equations.
// Spiral and circle bounds.
struct Model {
 A eps=A(1)/1000000000/1000000000/1000000000;
 A b=inflate(A(63)/64,A(1)/100000000),d=-4-b,L=1/(d*d-4*b-3),M=-L*(3*b+d*(4*b+3))/2,Q=-3*L*b*d;
 A a=A(11)/50,peak,h,u,e,p1,p2,inv;
 Z P{a,1};
 int id;
 A f(A y){return Q*(y+1)*(y+1/b)*(y+A(1)/3)*(y+1/d);}
 A df(A y){return 2*y*(1+y*(3*M+2*Q*y));}
 A R(A y){return 1+y*(p1+p2*y);}
 A dR(A y){return p1+2*p2*y;}
 A slope(A y){return df(y)*R(y)+f(y)*dR(y);}
 void circle(){
   A C=(1-d)/2,D=C*(3-b)/(b-d);
   A H0=1/(2*L*(b-d)),r=sqrt(D),A1=1/(2*L*(1-b)*(1-d));
   A B=9/(2*L*(3-b)*(3-d)),H=b*b/(L*(1-b)*(3-b)*(b-d)),g=A(28)/10000;
   A E=A1-H,U=D*A1-H,N=(1+D)*B+U,q=18*L*H0-D/C;
   A eta=r/C,den=9-d*d*eta*eta,c=-(3-d*eta*eta)/den,rad=(3-d)*eta/den;
   require(D>1&&r<D&&D<C&&den>0&&U>0&&H0>0&&Q>0,"chart");
   A I=r*(2*B+E),J=2*r*B*E,F=D*E*E;
   require(E>0&&B>0&&4*B*g<1&&J>34&&J<35&&F<13&&4*B*U<90,"off diagonal");
   A v=A(9)/10;
   require(I>0&&r-I*g>v&&2*J*v>F+J*J/50,"small t edges");
   require(4*J*v>F,"unbounded t edges");
   require(N-I>0&&q-r-(N-I)*g-2*J*g*g-sq((N-I)*g)/sq(r-1)>-A(1)/5,"loss");
   require(1/(4*H)>0&&1/(4*H)<g&&1/(2*A1)>g&&1/(2*B)>g,"threshold");
   require(2*g*H>A(516)/1000,"gap");
   // Normalized by j. For the tail p1 = p/j scales with t = signed 1/sqrt(j).
   require(c<0&&M>0,"linear bound");
   A linear=3*M*abs(inv)+sqrt(4*Q+(9*M*M-8*Q)*sq(inv));
   if(id<45)linear=p1/abs(inv);
   A low=H0*(1+6*Q*(c*c-rad*rad)*sq(inv)-sq(linear+(2*M-12*Q*c)*abs(inv))/(48*Q));
   low=low-eps;
   if(id<3)require(low-sq(inv)/5>A(90)/320,"low harmonic");
   else require(low-sq(inv)/5>A(160)/320,"high harmonic");
 }
 Model(int j,int i):h(j?-A(1)/3:A(-1)),id(i){
   if(i<45){
     int ell=(i+1)/2+1;
     inv=(i%2?1:-1)/sqrt(A(ell)*(ell+1));
   }else{
     auto point=[](int k){return (A(k)-64)/(24*64);};
     inv=hull(point(i-45),point(i-44));
   }
   p1=3*M*sq(inv)+inv*sqrt(4*Q+(9*M*M-8*Q)*sq(inv));
   p2=4*Q*sq(inv);
   circle();
   for(int k=0;k<32;k++){
     A y=-1+hull(A(k),A(k+1))/48;
     require(R(y)>0,"positive real potential");
   }
   A lo=-A(67)/100,hi=-A(54)/100;
   require(slope(lo)>0&&slope(hi)<0,"stationary bracket");
   for(int k=0;k<30;k++){
     A l=(lo+hi)/2,sl=slope(l);
     if(sl>0)lo=l;else if(sl<0)hi=l;else{
       A l1=(2*lo+hi)/3,l2=(lo+2*hi)/3;
       bool changed=false;
       if(slope(l1)>0){lo=l1;changed=true;}
       if(slope(l2)<0){hi=l2;changed=true;}
       if(!changed)break;
     }
   }
   peak=hull(lo,hi);u=peak-h;
   e=a*(1+a*a)*(1+u*dR(peak)/R(peak));
   require(peak>-1&&peak<-A(1)/3&&Q>0&&e>0&&a+e>13*A(28)/10000,"peak");
   if(!j){A v=(1/b-1)/u;require(v>0&&v<1&&abs((a+e)*ln(v)+e*(1-v))<3,"homotopy");}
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
   Jet v(w,near?1:0),b1=Jet(a)+Jet(e)*(1-v);
   Jet l(tail?A(0):ln(w),near?1/w:A(0),near?-1/(2*w*w):A(0));
   Jet p=Jet(a)*l+Jet(e)*(l+(1-v));
   Jet E=phase(p,tail?Z(hull(A(-1),A(1)),hull(A(-1),A(1))):cis(p.a.re()));
   Jet Y=Jet(h)+Jet(u)*v*E,D=E*(1+Jet(I)*b1);
   Jet prod=Jet(u*Q)*(Y+Jet(1/b))*(Y+Jet(1/d))*(Y+Jet(h<-A(1)/2?A(1)/3:A(1)));
   Jet J=(1+Jet(I)*b1)/prod; // w dX/dy

   Jet T=v*D*(1+Y*(Jet(p1)+Jet(p2)*Y));
   A A0=J.a.re()*a+J.a.im(),m=A(3)/5;
   if(!(A0>0))return false;
   A base=-(P*J.a).re(),ang=(P*T.a).re();
   Z PD=Z(a-b1.a.re(),1+a*b1.a.re())*E.a;
   Z R=1+Y.a*(p1+p2*Y.a);
   ang=w*(PD*R).re();
   base=-((a-b1.a.re())*prod.a.re()+(1+a*b1.a.re())*prod.a.im())/sq(abs(prod.a));
   A guard=A(1)/1000000;
   require(abs(prod.a)>guard&&abs(prod.a)<1/guard&&A0>guard,"uniform");
   base=base-eps; ang=ang-eps;
   A g=hull(0,A(28)/10000);
   A lin=-2*g*(P*J.a).im()+m*w*(2*w-1);
   A quad0=(P*J.a).re()*sq(g);
   A penalty=sq(m*u*w)*sq(abs(J.a))/A0;
   penalty=penalty+eps; lin=lin-eps; quad0=quad0-eps;
   if(near){
     // Both zeroth and first coefficients vanish identically at w=1.
     C0=-(P*J.c).re();C1=(P*T.c).re(); C0=C0-eps; C1=C1-eps;
     return true;
   }
   if(integrate){
     if(first)return baseLow>penalty&&angLow>0&&lin>0&&lin+13*quad0>0;
     if(baseLow>penalty&&angLow>0&&lin>0&&lin+13*quad0>0)return true;
     if(lower(baseLow*sq(w-1))>lower(base))base=lower(baseLow*sq(w-1));
     if(lower(angLow*sq(w-1))>lower(ang))ang=lower(angLow*sq(w-1));
   }
   base=base-penalty*sq(w-1);
   return quad(base+320*ang,lin,quad0,0,13)&&quad(base,lin,quad0+2*ang,0,13);
 }
 int end(int n){
   A b0=0,b1=0,t0=0,t1=0;
   A step=A(1)/n;
   for(int i=1;i<=n/2;i++){
     A w=hull(1-i*step,1-(i-1)*step);
     require(test(w,true,false),"jet");
     A s0=lower(C0),s1=lower(C1);
     if(i==1)require(s0>0&&s1>0,"jet signs");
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
int main(int argc,char**argv){
 try{
   if(argc!=4)throw std::runtime_error("args");
   int j=std::stoi(argv[1]),i=std::stoi(argv[2]),n=std::stoi(argv[3]);
   require(0<=j&&j<2&&0<=i&&i+n<=173&&n>0,"jobs");
   auto result=parallel_for_deterministic(n,8,[&](size_t k){
     Precision bits(256);
     int idx=i+int(k);
     try{
       Model geom(j,idx);
       int r=geom.end(1024)+geom.split(0,A(1)/2);
       flint_cleanup();return std::to_string(j)+" "+std::to_string(idx)+" "+std::to_string(r)+" "+geom.peak.canonical(9)+" "+geom.e.canonical(9);
     }catch(const std::exception& e){throw std::runtime_error("index "+std::to_string(idx)+" "+e.what());}
   });
   for(auto m:result)std::cout<<m<<"\n";
   flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
