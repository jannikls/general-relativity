// Low-frequency test extended to negative real frequencies.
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
  require(argc==3,"args");int k=std::stoi(argv[1]),count=std::stoi(argv[2]);require(k>=0&&k<count&&count==32,"slab");
  auto sheet=[&](int cell){
  R a=hull(R(cell),R(cell+1))*R(".435")/(count*8),W=a*a;
  R b=R(63)/64,d=-4-b,H0=d*d-4*b-3,L=1/(W+H0),C=(3-d)/2,D=(3-b)/2;
  R r=sqrt(D),g=R(".0028"),sigma=a*(1+L*W),top=R(".05")+R(".03")*a;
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
  require(gap>0&&I>0&&r-I*g>R(".96")&&r+gap*g+power(gap*g/(r-1),2)<R("1.44"),"row loss");
  require(g< L*(1-b)*(1-d)/(1+W)&&g<L*(3-b)*(3-d)/(9+W)&&L*(1-b)*(3-b)*(b-d)/(4*(b*b+W))<g,"threshold");
  for(R t0:{R(0),top})require(abs(r*(E[0]*t0+E[1]*(W*t0-sigma))/L)<R(".24"),"edge");
  require(abs(r*(E[0]+W*E[1])/L)<R("4") && abs(r*E[1]*sigma/L)<R(".24"),"absolute edge");
  int cap=60;
  auto tneg=[](int x){return -R(x)/1000;};
  while(cap>0 && !(abs(r*(E[0]*tneg(cap)+E[1]*(W*tneg(cap)-sigma))/L)<R(".24"))) --cap;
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
  const int n=2048;
  for(int i=0;i<n;i++){
    R phi=pi*hull(R(i)/n,R(i+1)/n);
    Z z;arb_sin_cos(acb_imagref(z.v),acb_realref(z.v),phi.v,precision);
    Z x=Z(r)*z,c=Z(C)-x,P=x*(1-x)*(Z(D)-x),Pd=Z(D)-2*Z(1+D)*x+3*x*x;
    Z Y=Pd/(2*c)+P/(4*c*c);
    auto V=[&](int j){auto& a=v[j];return (Z(a[0])+x*(Z(a[1])+x*(Z(a[2])+x*Z(a[3]))))/(c*c);};
    Z J=1/(Z(4*L)*c),S=J*(3-2*x)*(3-2*x);
    Z v00=V(0),v01=V(1),v11=V(2);
    Z A0=(v00+2*W*v01+W*W*v11)/(L*L),A1=(v01+W*v11)/(L*L),A2=v11/(L*L);
    require(S.re()>1&&J.re()>R(".88")&&A0.re()<0,"concavity");
    require(abs(J)<2&&abs(x-Y)<6&&abs(A0)<200&&abs(A1)<40&&abs(A2)<8,"uniform bounds");
    auto ok=[&](R t0,bool neg){
      R val=(J*(1-2*(neg?a:sigma)*t0)+t0*t0*A0-2*t0*sigma*A1+sigma*sigma*A2).re()
         -2*g*abs((t0*A0-sigma*A1).im())-2*g*(sigma+W*abs(t0))*abs(J.im())-g*g*W*J.re();
      return val>R(".095") && val+(J+x-Y).re()+R("2.29")*(1-z.re())>R("3.52");
    };
    require(ok(0,false)&&ok(top,false),"positive endpoints");
    while(cap>0&&!ok(tneg(cap),true)) --cap;
    require(cap>0,"negative endpoint");
  }
  return cap;
  };
  auto result=parallel_for_deterministic(8,8,[&](size_t j){Precision bits(256);int z=sheet(8*k+int(j));flint_cleanup();return z;});
  std::cout<<k<<" "<<count;
  for(auto j:result)std::cout<<" "<<j;
  std::cout<<"\n";
  flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
