#include "ctr.hpp"
// positivity of the contour integrand for x>=4 up to the outer horizon, uniformly for 0<kappa<=KT. Output: certified lower bound of (integrand*b^2/G).
A KT;atomic<long> cnt{0},bad{0},bc[4];mutex mu;A worst=100;
inline A maxabs(Z z){return up(ab(z));}
void put(A r,const char*w){cnt++;if(!(0<r)){bc[w[0]=='A'?0:w[1]-'0']++;if(bad++<5){lock_guard<mutex> l(mu);printf("BAD %s ",w);r.print(6);puts("");}}lock_guard<mutex> l(mu);if(r<worst)worst=r;}
// chart A: varpi=1/x in [0,1/4], k=kappa x in [0,6/5]
void chartA(A H,A rho,A t,A vp,A k){
 if(KT<low(k*vp))return;
 const A m=hull(0,q(109,1000)),m2=square(m);
 auto fun=[&](Z U,Z&f,Z&f1,Z&s1){Z W=U*k;s1=sinc(W*2);Z s2=sinc(W),ZZ=U*U*s2*s2/2;f=(t*square(square(vp))+rho*square(vp)*ZZ+ZZ*ZZ)/(U*s1);f1=rho*square(vp)+2*ZZ-ccos(W*2)/(U*s1)*f;};
 A G=0;const int n=3;
 for(int j=0;j<n;j++){Z f,f1,s1;fun(Z(1,H*slab(j,n)*vp),f,f1,s1);G=G+low(f1.re())/n;}
 G=low(G*H);if(!(0<G)){put(-1,"A:G");return;}
 Z U(1,H*vp),f,f1,s1;fun(U,f,f1,s1);
 Z g0=m2*(9*square(k)-15/(4*U*U*s1*s1));               // times varpi^2
 A af=ab(f),Li=square(vp)*square(vp)*square(vp)/sq(low(af)); // 1/L <= Li
 A Lu=up(Li);if(!(Lu<q(1,8))){{lock_guard<mutex> l(mu);static int c=0;if(c++<4){printf("L: ");for(A z:{H,rho,t,vp,k,af,Lu}){z.print(4);printf(" ");}puts("");}}put(-1,"A:L");return;}
 A fac=(1+4*Lu)/sqrt(1-2*Lu),a1=maxabs(f1),v2=square(square(vp));
 A dg=2+square(vp)*maxabs(g0);
 A r=1+square(vp)*g0.re()-up(ab(f.re())*vp*ab(g0.im()))/G-(sq(dg)*v2+m2*sq(a1)*(16+sq(fac)))/(4*sq(G));
 put(low(r),"A");
}
// charts near r_+: V=x'-iH, x'=distance to pi/(2 kappa). B1: x'<=4 ; B2: varpi=1/x'<=1/4, k=kappa x' < .371
void chartB(A H,A rho,A t,A xp,A kap,bool far,A vp,A k){
 if(far&&KT<low(k*vp))return;
 const A m=hull(0,q(109,1000)),m2=square(m);
 auto fun=[&](Z U,A kk,A kp,Z&f,Z&f1,Z&s1){Z W=U*kk;s1=sinc(W*2);Z c=ccos(W),c2=c*c,k2=square(kp);f=(k2*k2*t+k2*rho*c2/2+c2*c2/4)/(U*s1);
   A sc=far?square(k):square(kp); f1=(k2*rho+c2)*sc+ccos(W*2)/(U*s1)*f;};   // kappa^4 f' (times x'^2 when far)
 Z f,f1,s1;A G,kp=far?k*vp:kap;
 if(!far){Z V(xp,-H);fun(V,kap,kap,f,f1,s1);G=low(f.im());}
 else{G=0;for(int j=0;j<3;j++){Z a,b,c;fun(Z(1,-H*slab(j,3)*vp),k,kp,a,b,c);G=G+low(b.re())/3;}G=low(G*H);fun(Z(1,-H*vp),k,kp,f,f1,s1);}
 if(!(0<G)){put(-1,far?"B2:G":"B1:G");return;}
 // true G = kappa^-4 G (B1) ; kappa^-4 x'^-2 G (B2)
 Z V=far?Z(1,-H*vp):Z(xp,-H);
 Z g0=m2*(9*square(far?k:kap)-15/(4*V*V*s1*s1)); // times varpi^2 if far
 A sf=far?square(vp):A(1);
 A G0=far?up(square(square(k))*square(vp)):up(square(square(kap)));     // 1/G_true <= G0/G  : B2: kappa^4 x'^2 = k^4/x'^2
 A inv=up(G0/G);
 A dg=2+sf*maxabs(g0),a1=maxabs(f1);
 A Lu=up(sq(inv));if(!(Lu<q(1,8))){put(-1,"B:L");return;}
 A fac=(1+4*Lu)/sqrt(1-2*Lu);
 A FG=far?up(ab(f.re())/G)*vp:up(ab(f.re())/G);  // (F/G) * (varpi^2 from g0): F=kappa^-4 x'^-1 f, G=kappa^-4 x'^-2 G -> x' * varpi^2
 A r=1+sf*g0.re()-FG*ab(g0.im())-sq(dg*inv)/4-m2*sq(a1)*(16+sq(fac))/(4*sq(G));
 put(low(r),far?"B2":"B1");
}
int main(int argc,char**argv){
  check(argc==3||argc==4,"argument count");
  check(std::string(argv[1])=="256"||std::string(argv[1])=="512","precision");
  check(atoi(argv[2])>=1&&atoi(argv[2])<=16,"workers");
  if(argc==4) check(atoi(argv[3])>0,"kappa");
 prec=atoi(argv[1]);nt=atoi(argv[2]);KT=argc>3?q(atoi(argv[3]),1000):q(1,10);
 const int NH=20,NR=6,NT=4;
 parallel(NH*NR*NT,[&](int id){
  int h=id%NH,r=(id/NH)%NR,s=id/NH/NR;A H=hull(q(50+5*h,100),q(55+5*h,100)),rho=hull(q(33*r,10*NR),q(33*(r+1),10*NR)),t=hull(q(-44+22*s,100),q(-22+22*s,100));
  for(int i=0;i<16;i++)for(int j=0;j<48;j++)chartA(H,rho,t,hull(q(i,64),q(i+1,64)),hull(q(6*j,240),q(6*(j+1),240)));
  if(r<NR)for(int i=0;i<40;i++)for(int j=0;j<5;j++)chartB(H,rho,t,hull(q(i,10),q(i+1,10)),hull(KT*j/5,KT*(j+1)/5),false,0,0);
  for(int i=0;i<16;i++)for(int j=0;j<20;j++)chartB(H,rho,t,0,0,true,hull(q(i,64),q(i+1,64)),hull(q(371*j,20000),q(371*(j+1),20000)));
 });
 printf("boxes %ld undecided %ld smallest ratio ",(long)cnt,(long)bad);worst.print(8);puts("");
 printf("undecided by chart A %ld B1 %ld B2 %ld\n",(long)bc[0],(long)bc[1],(long)bc[2]);
 if(bad.load()!=0) return 1;
}
