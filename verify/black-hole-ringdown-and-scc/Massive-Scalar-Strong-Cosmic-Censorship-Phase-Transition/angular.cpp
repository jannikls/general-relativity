// Scalar bounds for the infinite power-series quadratic form.
// See the accompanying manuscript, section on the second exclusion.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using R=Arb;
int main(){
 try{
  Precision bits(256);
  R b=R(63)/64,d=-4-b,L=1/(d*d-4*b-3),C=(1-d)/2,D=C*(3-b)/(b-d);
  R h=1/(2*L*(b-d)),r=sqrt(D),A=1/(2*L*(1-b)*(1-d));
  R B=9/(2*L*(3-b)*(3-d)),H=b*b/(L*(1-b)*(3-b)*(b-d)),g=R(28)/10000;
  R E=A-H,U=D*A-H,N=(1+D)*B+U,q=18*L*h-D/C;
  R a=R(166)/1000,k=R(2036)/1000,c1=R(68)/100,c2=R(54)/100;
  R w=r/C;
  R f0=2*L*h*power((3+d*w)/(1+w),2),f4=2*L*h*power((3-d*w)/(1-w),2);
  R K=(f4-f0)/4;
  require(w>0&&w<1&&D>1&&D<C&&2*L>R(9)/1000&&h>R(3)/2,"chart");
  require(f0<a&&K<k&&K*w>c1&&(2*L-R(9)/1000)*h*power((3-d)*w,2)/2>c2,"circle envelope");
  R I=r*(2*B+E),J=2*r*B*E,F=D*E*E;
  require(E>0&&B>0&&4*B*g<1&&J>34&&J<35&&F<13&&4*B*U<90,"off-diagonal constants");
  R v=R(45)/100;
  require(r-I*g/2-k/4>v&&2*J*v>F+J*J/(144*4),"edges n>=2");
  require(J+F/(2*v)<50,"large t");
  R corr=w*(c1+2*c2);
  R off=k-r-corr;
  require(off-J*g*g>R(2)/5&&off+I*g<R(1)/2&&J+F*5/4<52,"first edge");
  R base0=q-N*g-a-2*k+c1*(1+w*w)+c2*(1+4*w*w)-R(3)/8;
  require(base0>-R(21)/10,"initial row");
  require(k-r+I*g<R(11)/10&&c1+c2>R(6)/5,"next row");
  R D1=(r-1)*(r-1),D2=N-I;
  require(D2>0&&q-r-a-D2*g-2*J*g*g>-R(1)/50,"constant loss");
  require(D2*D2*g*g/D1<R(3)/10&&2*D2*g<R(1)/100,"linear loss");
  require(3-R(21)/10-(90+39)/R(144)>0,"small t row 0");
  require(3-R(3)/100-R(11)/10+R(6)/5-R(2)/3-(90+R(4)*52/3)/144>0,"small t row 1");
  require(3-R(32)/100-90/R(144)>0,"small t tail");
  require(6*(R(3)/2-R(210)/320)>R(21)/10&&320/R(144)>2,"large t rows");
  require(1/(4*H)>0&&1/(4*H)<g&&R(1)/2/A>g&&1/(2*B)>g,"threshold");
  R M=-L*(3*b+d*(4*b+3))/2;
  require(M*M*9/1000>R(64)/10000,"mass coverage");
  std::cout<<"PASS infinite rows khalf="<<(1/(4*H)).canonical(12)
           <<" Mmu_hi="<<(M*sqrt(R(9)/1000)).canonical(12)
           <<" circle="<<K.canonical(12)<<" loss="<<(D2*D2*g*g/D1).canonical(12)<<"\n";
  flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
