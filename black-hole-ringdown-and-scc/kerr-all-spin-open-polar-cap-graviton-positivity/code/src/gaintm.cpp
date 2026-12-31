// certified lower bound of D for lowest-level modes: box in (a,u,sigma,eta): t=(k0 u-2a-sigma)/d, beta=(-6u+3a+3sigma+(3/4)sigma^2/u+eta)/(2 sqrt(u d)).
// stdin: a0 a1 u0 u1 s0 s1 eta0 eta1 (1e-6 units) k ; sigma = k*a + s. argv: prec P0 PN
#include "tm.hpp"
int main(int argc,char**argv){check(argc>=4,"arguments");prec=atoi(argv[1]);check(prec==256||prec==512,"precision");int P0=atoi(argv[2]),PN=atoi(argv[3]);check(0<=P0 && P0<PN,"partition");int v[8],kk;long id=0;static double PH[4]={1.0472,.9,.75,1.2};
 while(scanf("%d %d %d %d %d %d %d %d %d",v,v+1,v+2,v+3,v+4,v+5,v+6,v+7,&kk)==9){long me=id++;if(me%PN!=P0)continue;const int S=1000000;DO o;o.ok=false;o.why="thr";
  try{TM w[4];for(int k=0;k<4;k++)w[k]=var((q(v[2*k],S)+q(v[2*k+1],S))/2,(q(v[2*k+1],S)-q(v[2*k],S))/2,k);const Z two=2,th3=3;TM a=w[0],u=w[1],s=w[2]+Z(kk)*a,h=w[3],d=tsqrt(TM(1)-a*a),k0=two*inv(TM(1)+d),sud=tsqrt(u*d),isu=inv(sud);
   TM ep=a*isu,t=(k0*u-two*a-s)*inv(d),p=k0*a*tsqrt(u*inv(d)),be=Z(A(1)/2)*((th3*a+th3*s-Z(6)*u+Z(A(3)/4)*(s*s)*inv(u)+h)*isu);double e0=dbl(ep.c0().re())/2;
   for(int j=0;j<4;j++){DO x;x.ok=false;x.why="thr";try{x=dtmP(ep,p,t,be,e0<.06?16:14,e0<.06?.12:.1,e0<.06?45:60,PH[j],.05);}catch(TMerr&){}if(x.ok&&(!o.ok||o.low<x.low))o=x;if(!x.ok&&!o.ok)o.why=x.why;if(o.ok&&o.sumc<.05*std::fabs(o.Dc))break;}}catch(TMerr&){}
  if(o.ok)printf("%ld %.15g %.6g %.3g\n",me,arf_get_d(arb_midref(low(o.low).a),ARF_RND_DOWN)-1e-9,o.Dc,o.sumc);else printf("%ld -9 0 0 %s\n",me,o.why);fflush(stdout);}}
