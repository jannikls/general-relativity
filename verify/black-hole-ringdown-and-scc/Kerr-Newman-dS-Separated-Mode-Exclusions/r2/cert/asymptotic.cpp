// Derivatives on the double root sheet.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using R=Arb;
const R b=R(63)/64,d=-4-b,H=d*d-4*b-3;
struct Orbit {
 R r,F,D,F2,F3,N,Np,w,wp,K,Kp,U,Up,km,C,Cp;
 explicit Orbit(R x):r(x) {
   F=(r-b)*(r-1)*(3-r)*(r-d);
   D=-4*r*r*r+2*H*r+3*b+d*(4*b+3);
   F2=2*H-12*r*r; F3=-24*r;
   N=r*D-4*F; Np=r*F2-3*D;
   require(F>0&&N>0,"sheet");
   w=(sqrt(H*H+N*N/(4*F))-H)/2;
   wp=N*(2*Np*F-N*D)/(16*F*F*(H+2*w));
   K=D*D+2*F*D/r-2*F*F2;
   Kp=2*(D*D+F*F2)/r-2*F*D/(r*r)-2*F*F3;
   U=(H+w)*(r*r+w)+N/4;
   Up=wp*(r*r+w)+(H+w)*(2*r+wp)+Np/4;
   km=(1-b)*(3-b)*(b-d)/(2*(H+w)*(b*b+w));
   C=K-4*U*U*km*km;
   Cp=Kp-8*U*km*km*(Up-U*wp*(1/(H+w)+1/(b*b+w)));
 }
 void check(){
   require(wp<0&&Cp>0&&U>0&&km>0,"simple");
   R a=sqrt(w),L=1/(H+w),Xi=1+L*w,A=r*r+w;
   R D0=F*L,D1=D*L,D2=F2*L,D3=F3*L;
   R v=Xi*(a+sqrt(D0))/(A+a*sqrt(D0)),l=Xi-a*v,J=A*v-a*Xi;
   R c=sqrt((1-L*w)*l*l+2*a*v*l),cp=a*(L*w*l-a*v)/c;
   R Pv=2*A*J+2*a*D0*l,Pvv=2*A*A-2*w*D0,Prv=4*r*(J+A*v)+2*a*D1*l;
   R Prr=8*r*r*v*v+4*v*J-D2*l*l,Prrr=24*r*v*v-D3*l*l,Prrv=16*r*r*v+4*(J+A*v)+2*a*D2*l;
   require(Prr>0&&Pv>0&&c>0,"barrier");
   R dv=D0*c/Pv,dr=(D1*c-Prv*dv)/Prr;
   R b1=(D1*dr/D0+(Prrr*dr+Prrv*dv-D2*c)/(2*Prr)-(Prv*dr+Pvv*dv-D0*cp)/Pv)/2;
   R slope=Cp*2*a/(16*U*U*km*km*wp);
   R k=-b1/slope;
   require(b1>0&&slope<0&&k>0,"ordering");
   std::cout<<r.canonical(54)<<" "<<a.canonical(54)<<" "<<b1.canonical(42)<<" "<<slope.canonical(42)<<" "<<k.canonical(42)<<"\n";
 }
};
int main(){
 Precision bits(256);
 R lo("1.011297540995852152281679743568955830157038848570061283457801"),hi=lo+R("1e-60");
 require(Orbit(lo).C<0&&Orbit(hi).C>0,"bracket");
 Orbit(hull(lo,hi)).check();
}
