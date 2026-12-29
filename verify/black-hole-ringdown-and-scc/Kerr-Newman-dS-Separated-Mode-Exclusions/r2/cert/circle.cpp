// Scalar estimates on a wider spin range.
// Simultaneous Zeeman and mass circle. Products divided by P exactly
// by the residue identity, before enclosing on the circle.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using R=Arb;using Z=Acb;
using Poly=std::array<R,7>;
Poly mul(Poly a,Poly b){
 Poly c{};
 for(int i=0;i<7;i++)for(int j=0;j+i<7;j++)c[i+j]=c[i+j]+a[i]*b[j];
 return c;
}
int main(int argc,char**argv){
 try{
  Precision bits(256);
  { // Charge and geometry on the proposed coupled interval.
    R t=1;for(int i=0;i<100;i++)t=t/R(10000000000LL);
    R a=hull(R(0),t),b=R(63)/64,D=13+4*b+b*b,h=1/(D+a*a);
    R q=h*3*b*(4+b)-a*a,M=h*(1+b)*(3+b)*2,B=M*M-q*(1-h*a*a);
    R k=sqrt(B*B+4*h*a*a*q*q),e=(k-B)/(2*q*h),kap=h*(1-b)*(3-b)*(4+2*b)/(2*(b*b+a*a));
    require(q>R(".8")&&q<R(".9")&&M>R(".87")&&M<R(".90")&&k>R(".03")&&e>R(".91")&&e<R(".93")&&R(7)/(2500*kap)>R(".516"),"coupled geometry");
  }
  int k=std::stoi(argv[1]),count=std::stoi(argv[2]);

  R W=hull(R(0),R(".000025"));
  R b=R(63)/64,d=-4-b,H0=d*d-4*b-3,L=1/(W+H0),C=(3-d)/2,D=(3-b)/2;
  R r=sqrt(D),g=R(".0028");
  R E[2],N[2],B[2],A[2]; Poly t[2],p[2];
  for(int j:{0,1}){
    auto f=[&](R x){return j?R(1):x*x;};
    A[j]=f(1)/(2*(1-b)*(1-d));
    B[j]=f(3)/(2*(3-b)*(3-d));
    E[j]=A[j]-f(b)/((1-b)*(3-b)*(b-d));
    N[j]=(1+D)*B[j]+(D-1)*A[j]+E[j];
    t[j]=mul({-B[j]*D,N[j],-(B[j]+E[j])},{C,-1});
    p[j]=j?Poly{1}:Poly{9,-12,4};
  }
  R I=r*(2*(B[0]+W*B[1])+E[0]+W*E[1])/L;
  R gap=(power(r-1,2)*(B[0]+W*B[1])+(D-1)*(A[0]+W*A[1])+(1-r)*(E[0]+W*E[1]))/L;
  require(gap>0&&I>0&&r-I*g>R(".96")&&r+gap*g+power(gap*g/(r-1),2)<R("1.30"),"row loss");
  require(g< L*(1-b)*(1-d)/(1+W)&&g<L*(3-b)*(3-d)/(9+W)&&L*(1-b)*(3-b)*(b-d)/(4*(b*b+W))<g,"threshold");
  require(abs(r*(E[0]+W*E[1])/L)<R("3.47")&&abs(r*E[1]/L)<1&&r<R("1.004"),"Zeeman");
  Poly v[3];
  for(int j:{0,1,2}){
    Poly num=mul(t[j/2],t[(j+1)/2]),s=mul(p[j/2],p[(j+1)/2]);
    for(int i=0;i<=6;i++)num[i]=num[i]-s[i]/64;
    for(int i=6;i>=3;i--){
      v[j][i-3]=num[i];
      num[i-1]=num[i-1]+(1+D)*num[i];
      num[i-2]=num[i-2]-D*num[i];
    }
    for(int i=0;i<3;i++)require(num[i].contains_zero(),"residue consistency");
  }
  R pi;arb_const_pi(pi.v,precision);
  const int n=8192;
  for(int i=k*n;i<(k+1)*n;i++){
    R phi=pi*hull(R(i)/(n*count),R(i+1)/(n*count));
    Z z;arb_sin_cos(acb_imagref(z.v),acb_realref(z.v),phi.v,precision);
    Z x=Z(r)*z,c=Z(C)-x,P=x*(1-x)*(Z(D)-x),Pd=Z(D)-2*Z(1+D)*x+3*x*x;
    Z Y=Pd/(2*c)+P/(4*c*c);
    auto V=[&](int j){auto& a=v[j];return (Z(a[0])+x*(Z(a[1])+x*(Z(a[2])+x*Z(a[3]))))/(c*c);};
    Z J=1/(Z(4*L)*c),S=J*(3-2*x)*(3-2*x);
    Z v00=V(0),v01=V(1),v11=V(2);
    Z A0=(v00+2*W*v01+W*W*v11)/(L*L),A1=(v01+W*v11)/(L*L),A2=v11/(L*L);
    require(S.re()>1&&J.re()>R(".88")&&abs(J)<2&&abs(A0)<163&&abs(A1)<28&&abs(A2)<6,"multiplier");
    for(int a:{0,1}){
      Z z0=x-Y+a*A0/144;
      require((S/2+z0).re()>R("1.54"),"mass");
      require((2*J+z0).re()+R("2.5")*(1-z.re())>R("3.85"),"angular");
    }
  }
  std::cout<<k<<" "<<count<<" "<<n<<" "<<power(gap*g/(r-1),2).canonical(12)<<"\n";
  flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
