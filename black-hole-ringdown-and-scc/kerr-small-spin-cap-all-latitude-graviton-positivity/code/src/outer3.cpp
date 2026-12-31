// Outer latitudes x >= Xi a up to and including the poles. gamma^2 = a/R <= 1/Xi, R^2 = x^2+a^2, b^2 = omega a^2 R^2.
// Upper masses: finite heat estimate (semigroup domination on S^2 with an explicit modulus). Lower mass: compact trial (coherent state in radial gauge).
#include "../src2/integrate.hpp"
#include "../emit.hpp"
// outer3: spins 0<a<=A0. Radial continuity enters through tolD: eps = a R/(b sqrt d) <= 1.001 A0/b, i.e. floored momentum PF = A0*b_low.
A G0;                                  // gamma
A PFO(const A&lb){return lb;}
A Lnn(){return 2*log(A(2));}
// modulus factor 1 + 2 ln2 ( e^{z^2/4}(1+sqrt(pi) z) - 1 ), z = Lipschitz constant * sqrt(2 tau)
A modfac(A z,A H=0){ if(!(H<1))return A(-1); A w=z/sqrt(1-H); return up(1+Lnn()*(exp(sq(w)/4)*(1+sqrt(pi())*w)/(1-H)-1)); }
const A&T1(){static A t=1+pow(A(10),-3);return t;} // 1+tau <= 1.001 since tau = s/sqrt(omega d) <= 1e-4 s, s <= 10
// per helicity (sign=+1: sigma=-2) or both (sign=0) mass bound through energy E with weight exp(-nu (t-b^2)) , nu of either sign
A mass(A E,A b,A nu,int both,int dir=0){
 static vector<A> grid; if(grid.empty()){double v=0.0002;while(v<=10){A x;arb_set_d(x.a,v);grid.push_back(x);v*=1.35;}}
 A best=-1; double Ed=arf_get_d(arb_midref(E.a),ARF_RND_NEAR),bd=arf_get_d(arb_midref(b.a),ARF_RND_NEAR),nd=arf_get_d(arb_midref(nu.a),ARF_RND_NEAR),g=arf_get_d(arb_midref(G0.a),ARF_RND_NEAR);
 // choose s in floating point, then certify at that s
 double bv=1e300;int bi=0,be=0;const double et[4]={.02,.1,.3,.5};
 for(int i=0;i<(int)grid.size();i++){double s=arf_get_d(arb_midref(grid[i].a),ARF_RND_NEAR);
  double z=8*sqrt(2.)*pow(s,1.5)*sqrt(bd)*g+2*sqrt(2.)*nd*pow(bd,1.5)*sqrt(s)*g,H=dir>0?2*s*nd*bd*g*g:0;if(H>=.9)continue;z/=sqrt(1-H);
  double base=log(bd/(2*s))+s*(Ed+8*bd)+log(1+1.3863*(exp(min(700.,z*z/4))*(1+1.7725*z)/(1-H)-1));
  for(int k=0;k<4;k++){double v=base+(nd>0?nd*nd*g*g*bd/(4*et[k]*s)-.5*log(1-et[k]):0);if(v<bv){bv=v;bi=i;be=k;}if(!(nd>0))break;}}
 A s=grid[bi],eta=A(0);{static A e4[4]={q(1,50),q(1,10),q(3,10),q(1,2)};eta=e4[be];}
 A z=8*sqrt(A(2))*s*sqrt(s*b)*G0+2*sqrt(A(2))*nu*b*sqrt(b*s)*G0+pow(A(10),-9),H=dir>0?2*s*nu*b*sq(G0)+pow(A(10),-12):A(0);
 check(nu<4000 && s<10,"heat time or tilt");
 z=up(z*(1+pow(A(10),-8))+pow(A(10),-5));H=up(H*(1+pow(A(10),-8))+pow(A(10),-10));
 A m=modfac(z,H);check(0<m,"modulus");
 A v=b/(2*s)*T1()*m*exp(s*E+8*b*s*pow(A(10),-8))*(both?2*cosh(8*b*s):exp(8*b*s))*(1+pow(A(10),-6));
 if(0<nu)v=v*exp(sq(nu*G0)*b*(1+pow(A(10),-8))/(4*eta*s))/sqrt(1-eta);
 return up(v);
}
int main(int argc,char**argv){
 init(argc,argv);readall();A dE=q(atoi(argv[4]),1000),dt=q(atoi(argv[5]),1000);
 G0=exp(-log(A(10))*q(atoi(argv[3]),10));const A tiny=pow(A(10),-6);
 A pi2=sq(pi()),gain=0,ideal=0,worst=0;
 const int i0=atoi(argv[6]); A Dmax=0;int first=0;   // table only used for b>=i0/100 with the small-momentum allowance
 for(int i=i0;i<120;i++){
  A lb=q(i,100),ub=q(i+1,100),b=hull(lb,ub),db=q(1,100);
  Kernel K(hull(0,q(1,10000)),sq(b)+hull(-dt,dt),PFO(lb));
  A D=low(K.band(low(-3*b)-dE/2-tiny,up(-3*b)+dE/2+tiny));if(!(0<D))continue;
  ideal=ideal+pow(lb,3)*db/pi2*D;
  A eE=q(844,100)*G0+q(146,10)*sq(G0)/lb+pow(A(10),-7),eT=q(283,100)*ub*G0+q(5,2)*sq(G0)+pow(A(10),-7);
  // C1 = int 2 M(E_c+v)/v^3 dv, E_c = -6 b (cell: use -6 lb so that E_c+8b <= -6lb+8ub)
  A C1=0,v=dE,Ec=-6*lb;for(int j=0;j<60;j++){A w=up(v*q(5,4));C1=C1+mass(Ec+w,ub,0,0)*(1/sq(v)-1/sq(w));v=w;}
  C1=up(C1+ub*exp(1+2*ub/v+8*ub/v)*2/v); // v>=1e4: s=1/v, modulus<2
  A C2=mass(Ec+dE,ub,0,0);
  A def=up(sqrt(C1)*eE+sqrt(C2)*eT/dt+pow(A(10),-9)),amp=low(sqrt(A(2))*lb*(1-pow(A(10),-9))-def);
  if(!(0<amp))continue;
  if(!first)first=i; if(Dmax<D)Dmax=D;
  A r=up(def/(sqrt(A(2))*lb));if(worst<r)worst=r;
  if(i%23==5){printf("b %d Dmin ",i);D.print(6);printf(" C1 ");C1.print(5);printf(" C2 ");C2.print(5);printf(" relative defect ");r.print(5);puts("");}
  gain=gain+2*lb*db/(4*pi2)*sq(amp)*D;
 }
 printf("first certified cell %d largest table value used ",first);Dmax.print(6);puts("");
 printf("gain, ideal mass ");ideal.print(10);printf(" certified ");low(gain).print(10);printf(" largest defect ");worst.print(5);puts("");fflush(stdout);
 vector<A> lowCosts(2061),R2(2061),R3(2061),R4(2061);const A p0=hull(0,q(1,10000));const A hh=1/(2*pi());
 parallel(2061,[&](int i){
  bool in=i<120;A lb=in?q(i,100):q(6,5)+q(i-120,50),ub=in?q(i+1,100):q(6,5)+q(i-119,50),db=ub-lb,b=hull(lb,ub),jac=2*ub*db;
  auto outside=[&](A E,A del){A X=E+8*ub+1,nu=2/(G0*sqrt(ub*X));nu=up(nu);return up(hh*exp(-nu*(del-tiny))*(mass(E,ub,nu,1)+mass(E,ub,nu,1,1)));};
  if(in){
   Kernel K(p0,sq(b)+hull(-dt-tiny,dt+tiny),i<i0?A(1):PFO(lb));A prev=0,z=28,o=0,zf=-8*ub-1;
   for(int e:{22,18,14,12,10,8,7,6,5,4,3,2,1,0,-1,-2,-3,-4,-5,-6,-7,-8,-9,-10,-11}){A a=hi(zf,A(e)),l=i<i0?hh:-K.band(low(a)/2,z/2);
    if(prev<l){o=o+(l-prev)*mass(z,ub,0,1);prev=l;}z=a;if(!(zf<A(e)))break;}
   if(prev<hh)o=o+(hh-prev)*mass(zf,ub,0,1);       // energies below the local floor
   lowCosts[i]=up(jac*(o+outside(28,dt)));
  }
  auto thermal=[&](A E){A t=10*hh*exp(-6*sq(lb)*(1-tiny))*mass(E,ub,6,1)*(1+tiny);A n1=q(1,1)/ub;return up(small(up(t),up(10*hh*exp(-n1*sq(lb)*(1-tiny))*mass(E,ub,n1,1)*(1+tiny))));};
  A o=0,prev=0,bestT=in?A(0):thermal(energy[NM-1]),bestF=0;
  for(int k=NM-1;k>=1;k--){A M=mval[k-1],del=M/100,tu=up(sq(ub)+del+tiny),l;
   if(tu<M*q(44,100)){Kernel K(p0,hull(low(sq(lb)-del-tiny),tu),A(1));l=K.far(k);}else{A x=low(sq(lb)-del-tiny);l=0<x?up(hfun(x,x)):hh;check(M*q(39,100)<x,"thermal far");}
   if(prev<l){o=o+(l-prev)*mass(energy[k],ub,0,1);prev=l;}
   o=o+outside(energy[k],del);
   if(!in){A T=thermal(k>1?energy[k-1]:A(28));if(o+T<bestT+bestF){bestT=T;bestF=o;}}}
  R2[i]=up(jac*(in?o:bestF));if(!in)R3[i]=up(jac*bestT);
  A E=energy[NM-1],M=mval[NM-1],w=0;for(int j=0;j<12;j++){w=w+exp(-q(3,10)*M)*mass(2*E,ub,0,1);E=2*E;M=M*exp(log(A(2))*2/3);}
  R4[i]=up(jac*(w+exp(-q(3,10)*M)*8*ub*(2*E+8*ub)*2)); // remaining doublings, ratio <= 1/2 , e*modulus < 4
 });
 A L1=0,L2=0,L3=0,L4=0,pre=1/(4*pi2)*(1+tiny);for(int i=0;i<2061;i++){L1=L1+lowCosts[i];L2=L2+R2[i];L3=L3+R3[i];L4=L4+R4[i];}
 L1=up(L1*pre);L2=up(L2*pre);L3=up(L3*pre);L4=up(L4*pre);
 printf("loss E<28 b<6/5 ");L1.print(10);printf(" b>6/5 ");L3.print(6);printf(" 28<=E<=4192 ");L2.print(10);printf(" E>4192 ");L4.print(4);puts("");
 A tot=low(gain-L1-L2-L3-L4);
 printf("net14 %ld %ld %ld %ld %ld %ld\n",down14(gain),-down14(-L1),-down14(-L2),-down14(-L3),-down14(-L4),down14(tot));
 printf("outer floor for N ");tot.print(12);puts(q(39,10000)<tot?" PASS":" FAIL");
}
