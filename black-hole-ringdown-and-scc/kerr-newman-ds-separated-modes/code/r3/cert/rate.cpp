#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using A=Arb;
A sq(A a){A c;arb_sqr(c.v,a.v,precision);return c;}
const A b=A(63)/64,d=-4-b,H=b*b+4*b+13,c1=3*b+d*(4*b+3),nb=(1-b)*(3-b)*(b-d)/4;
const A floorA(".434402153182699721586101833904395390272402825301223377486561");
struct Rate{
 A q,j,a,slope,half;
 explicit Rate(A R){
  A f=(R-b)*(R-1)*(3-R)*(R-d),df=2*R*(H-2*sq(R))+c1,dd=2*H-12*sq(R),n=R*df-4*f;
  A kk=sq(df)+2*f*df/R-2*f*dd,kp=2*(sq(df)+f*dd)/R-2*f*df/sq(R)+48*f*R;
  require(f>0&&df>0&&n>0&&kk>0,"sheet");
  q=R*n/df;j=16*sq(R)*f/sq(df);
  A dq=-2*R*kk/sq(df),dj=16*sq(R)*kk/(df*sq(df));
  A w0=2*sq(q)/(j*(H+sqrt(sq(H)+4*sq(q)/j)));
  a=sqrt(w0);
  A wp=(2*q*dq-dj*w0*(H+w0))/(j*(H+2*w0));
  A U=sq(R)+w0+n/(4*(H+w0));
  A Up=2*R+wp+(R*dd-3*df)/(4*(H+w0))-n*wp/(4*sq(H+w0));
  half=2*nb*U/((sq(b)+w0)*sqrt(kk));
  A gp=half*(Up/U-wp/(sq(b)+w0)-kp/(2*kk));
  A wc=sq(hull(floorA,floorA+A("1e-60")));
  A ep=dj*(H+wc)-2*q*dq/wc;
  require(ep>0&&wp<0,"monotone");
  slope=-gp/ep;
 }
};
int main(int argc,char**argv){
 try{
  Precision bits(352);
  require(argc==2&&std::stoi(argv[1])==0,"index");
  A lo("1.011297540995852152281679743568955830157038848570061283457801"),hi=lo+A("1e-60");
  require(Rate(lo).half>A(".5")&&Rate(hi).half<A(".5"),"bracket");
  for(int i=0;i<36;i++){
    A x=(lo+hi)/2,g=Rate(x).half;
    if(g>A(".5"))lo=x;else if(g<A(".5"))hi=x;else throw std::runtime_error("unresolved");
  }
  A a=Rate(hull(lo,hi)).a;
  require(a>floorA&&a<floorA+A("1e-60"),"orbit");
  A mn=1;
  for(int i=0;i<1024;i++){
    auto at=[](int j){return A("1.01129")+A(".00171")*j/1024;};
    Rate r(hull(at(i),at(i+1)));
    require(r.slope>A(".018"),"derivative");
    mn=lower(hull(mn,r.slope));
  }
  require(Rate(A("1.0018")).q>A(".997")&&Rate(A("1.235")).q<A(".90"),"cover");
  std::cout<<hull(lo,hi).canonical(68)<<" "<<a.canonical(68)<<" "<<mn.canonical(8)<<" 1024\n";
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
