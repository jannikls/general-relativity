// Scalar spiral with wide shift range and adaptive subdivision.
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
 A b=A(63)/64,d=-4-b,aa=hull(0,A("0.000025")),L=1/(aa+d*d-4*b-3),M=-L*(3*b+d*(4*b+3))/2,Q=-3*L*b*d;
 A rot,sh;
 A a=A(11)/50,peak,h,u,e,l;
 Z P{a,1};
 int id;
 Model(int j,int i,int count,A q):rot(q),sh(aa-rot),h(j?-A(1)/3:A(-1)),id(i){
   auto point=[&](int n){return (-615+A(133)*n/count)/1000;};
   auto f=[&](A x){return Q*(x+1)*(x+1/b)*(x+A(1)/3)*(x+1/d);};
   auto df=[&](A x){return 2*x*(1-aa*L+x*(3*M+2*Q*x));};
   auto slope=[&](A x){return 2*(M+Q*x+L/(x*x*x));};
   auto corr=[&](A x){return f(x)*4*sh*x/(1+sh*x*x);};
   for(int k:{0,count}){
     A x=point(k),sgn=k?-1:1;
     require(sgn*(df(x)-corr(x))>0&&sgn*(slope(x)-corr(x)/(x*x))>0,"bracket");
   }
   if(i<0){
     A x=point(0),y=point(count);
     for(int t=0;t<25;t++){
       A z=(x+y)/2,w=df(z)-corr(z);
       if(w>0)x=z;else if(w<0)y=z;else {
         A v=(x+z)/2,u=(y+z)/2;
         if(df(v)>corr(v))x=v;
         if(df(u)<corr(u))y=u;
       }
     }
     require(df(x)>corr(x)&&df(y)<corr(y),"fixed bracket");
     peak=hull(x,y);l=0;e=a*(1+a*a);
   } else{
     peak=hull(point(i),point(i+1));
     A p=hull(df(point(i)),df(point(i+1)))-corr(peak);
     require(2+peak*(12*M+12*Q*peak)<0,"concavity");
     A S=hull(slope(point(i)),slope(point(i+1)))-corr(peak)/(peak*peak);
     require(Q*power(peak,4)<3*L&&S-p>0,"mass slope");
     l=-p/(S-p);
     e=a*(1+a*a)*(1-(peak-h)*p/f(peak));
   }
   u=peak-h;
   require(peak>-1&&peak<-A(1)/3&&Q>0&&e>0&&(a+e)*A("0.889")>12*A(28)/10000,"peak");
   if(!j){A v=(1/b-1)/u;require(v>0&&v<1&&abs((a+e)*ln(v)+e*(1-v))<3,"homotopy");}
 }
 bool quad(A x,A y,A z,A left,A right,int depth=0){
   A p=x+left*(y+left*z),q=x+right*(y+right*z),r=x+(left+right)*y/2+left*right*z;
   if(p>0&&q>0&&r>0)return true;
   if(depth==3||!(p>0&&q>0))return false;
   A midpt=(left+right)/2;
   return quad(x,y,z,left,midpt,depth+1)&&quad(x,y,z,midpt,right,depth+1);
 }
 A C0,C1; bool pass=false;
 bool test(A w,bool near,bool tail) {
   Jet v(w,near?1:0),b1=Jet(a)+Jet(e)*(1-v);
   Jet l(tail?A(0):ln(w),near?1/w:A(0),near?-1/(2*w*w):A(0));
   Jet p=Jet(a)*l+Jet(e)*(l+(1-v));
   Jet E=phase(p,tail?Z(hull(A(-1),A(1)),hull(A(-1),A(1))):cis(p.a.re()));
   Jet Y=Jet(h)+Jet(u)*v*E,D=E*(1+Jet(I)*b1);
   Jet prod=Jet(u*Q)*(Y+Jet(1/b))*(Y+Jet(1/d))*(Y+Jet(h<-A(1)/2?A(1)/3:A(1)));
   Jet J=(1+Jet(I)*b1)/prod; // w dX/dy
   Jet W=Jet(id==-1?-2*L:A(0))/(Y*Y)-Jet(2*M)*Y-Jet(2*Q)*Y*Y;
   Jet T=v*D*(1-Jet(this->l)+Jet(this->l)/(Y*Y));
   Jet realShift=1+Jet(sh)*Y*Y;
   Jet JJ=J*realShift*realShift;
   Z mass=1+Z(aa)*Y.a*Y.a;
   Z spin=Z(hull(A(0),A(1)))*rot;
   Z pol=Z(hull(A(0),A(1)))*aa;
   A A0=J.a.re()*a+J.a.im(),m=A(3)/5;
   if(!(A0>0))return false;
   A base=-(P*J.a).re(),ang=(P*T.a).re();
   Z PD=Z(a-b1.a.re(),1+a*b1.a.re())*E.a;
   Z R=1+this->l*(1/(Y.a*Y.a)-1);
   ang=w*(PD*R).re();
   Z prod2=realShift.a*realShift.a*Z(prod.a.re(),-prod.a.im());
   base=-((a-b1.a.re())*prod2.re()-(1+a*b1.a.re())*prod2.im())/sq(abs(prod.a));
   A g=hull(0,A(28)/10000);
   A lin=-2*g*(P*(J.a*mass*realShift.a+w*D.a*(spin-pol))).im()+m*w*(2*w-1);
   A quad0=(P*(J.a*mass*mass-w*D.a*pol)).re()*sq(g)+w*(P*D.a*W.a).re();
   A penalty=sq(m*u*w)*sq(abs(J.a))/A0;
   if(near){
     // Both zeroth and first coefficients vanish identically at w=1.
     A c=-(P*JJ.c).re()-penalty,k=(P*T.c).re();
     pass=c>0&&k>0&&lin>0&&lin+12*quad0>0; C0=-(P*JJ.c).re();C1=k;
     return true;
   }
   if(integrate){
     if(first)return baseLow>penalty&&angLow>0&&lin>0&&lin+12*quad0>0;
     if(baseLow>penalty&&angLow>0&&lin>0&&lin+12*quad0>0)return true;
     if(lower(baseLow*sq(w-1))>lower(base))base=lower(baseLow*sq(w-1));
     if(lower(angLow*sq(w-1))>lower(ang))ang=lower(angLow*sq(w-1));
   }
   base=base-penalty*sq(w-1);
   if(id>=0)return quad(base,lin,quad0,0,8)&&quad(base+512*ang,lin,quad0,0,12)&&quad(base,lin,quad0+ang/3,8,12);
   return quad(base,lin,quad0,0,8)&&quad(base+512*ang,lin,quad0,0,12)&&
          quad(base,lin,quad0+ang,8,12);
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
     if(id<0&&y>A(3)/4&&test(hull(x,1),true,false)&&pass)return 1;
     if(test(hull(x,y),false,arb_is_zero(x.v))&&!arb_equal(y.v,A(1).v))return 1;
   }catch(const std::domain_error&){}
   if(depth>=30)throw std::runtime_error("unresolved w="+x.str(12)+" h="+h.str());
   A c=(x+y)/2;
   return split(x,c,depth+1)+split(c,y,depth+1);
 }
};
}

int cover(int j,int idx,int n,A lo,A hi,int depth=0){
  try{
    Model geom(j,idx,n,hull(lo,hi));
    if(idx>=0&&(geom.l<0||geom.l>1))return 1;
    return geom.end(1024)+geom.split(0,A(1)/2);
  }catch(const std::exception& e){
    if(depth>=6)throw std::runtime_error("index "+std::to_string(idx)+" q="+lo.str()+" "+e.what());
    A midpt=(lo+hi)/2;
    return cover(j,idx,n,lo,midpt,depth+1)+cover(j,idx,n,midpt,hi,depth+1);
  }
}
int main(int argc,char**argv){
 try{
   require(argc==4,"inputs");
   int j=std::stoi(argv[1]),i=std::stoi(argv[2]),n=std::stoi(argv[3]);
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(256);
     int idx=i<0?i:8*i+int(k),z=i<0?int(k):0;
     int total=0;
     for(int r=z;r<(i<0?z+1:8);r++){
       total+=cover(j,idx,n,A(11)*(r-4)/400,A(11)*(r-3)/400);
     }
     flint_cleanup();return total;
   });
   std::cout<<j<<" "<<i<<" "<<n;
   for(auto m:result)std::cout<<" "<<m;
   std::cout<<"\n";flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
