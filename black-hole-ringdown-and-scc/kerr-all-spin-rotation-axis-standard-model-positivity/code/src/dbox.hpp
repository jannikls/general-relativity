#pragma once
// Certified enclosure of the finite-spin mode factor D(eps,t,p,beta) on a whole parameter box, uniform down to eps=0 and p=0.
// Far lemma: Taylor polynomial of Y at the outer horizon, |Y-Ytilde| <= Delta r^{n-1}/(n-1-K). Inner part: Riccati variable v=theta S/S with a propagated radius.
#include "base.hpp"
#include <complex>
typedef std::complex<double> cd;
inline double dbl(const A&x){return arf_get_d(arb_midref(x.a),ARF_RND_NEAR);}
inline A fromd(double x){A r;arb_set_d(r.a,x);return r;}
inline Z fromc(cd x){return Z(fromd(x.real()),fromd(x.imag()));}
struct DOut{A lnS2,D,thr;bool ok;double maxrad;const char*why;};
inline A thermfull(const A&t){ // t/(1-exp(-2 pi t)), increasing in t
  auto f=[&](const A&x)->A{if(arb_contains_zero(x.a)){return A(1)/(2*pi())+x/2+err(A(0),up(ab(x))*up(ab(x))*pi());}return x/(1-exp(-2*pi()*x));};
  return hull(f(low(t)),f(up(t)));
}
inline DOut dbox(const A&eps,const A&t,const A&p,const A&be,double rho1=9.,int NS=420,double rho0=.002){
  const int n=16;DOut o;o.ok=false;o.maxrad=0;o.why="";
  const A e=eps/2;const Z i1=I;
  // --- far lemma
  Z B0=I*(1+p*e+t*sq(e))+sq(e),B1=I*(p+2*t*e),B2=I*t-1;
  std::vector<Z> Y(n+1),N;auto Nk=[&](int k){Z s=0;for(int j=0;j<=k;j++)if(j<=n&&k-j<=n)s=s+Y[j]*Y[k-j];if(k<=n)s=s-Y[k];return s;};
  std::vector<Z> NN;
  auto lhs=[&](int k,bool lead)->Z{ // coefficient of w^k of B Y + w g (Y^2-Y) - w g^2 Y_w , without the Y_k term when lead=false
    Z s=0;auto y=[&](int j)->Z{return j>=0&&j<=n?Y[j]:Z(0);};
    if(lead)s=s+(B0-k*sq(e))*y(k);
    s=s+B1*y(k-1)+B2*y(k-2);
    if(k>=2)s=s+NN[k-2]-(k-2)*y(k-2);
    if(k>=1)s=s+NN[k-1]*e-2*(k-1)*(y(k-1)*e);
    return s;};
  auto R=[&](int k)->Z{ if(k==0)return 3*I*(1+p*e/2)-be*e; if(k==1)return 3*I*p/2-be; return Z(0);};
  for(int k=0;k<=n;k++){Y[k]=(R(k)-lhs(k,false))/(B0-k*sq(e));NN.push_back(Nk(k));}
  for(int k=n+1;k<=2*n;k++)NN.push_back(Nk(k));
  const A radiusOne=1/fromd(rho1);A Delta=0;
  for(int k=n+1;k<=2*n+2;k++){Z s=0;auto y=[&](int j)->Z{return j>=0&&j<=n?Y[j]:Z(0);};
    s=B1*y(k-1)+B2*y(k-2)+NN[k-2]-(k-2)*y(k-2);if(k-1<=2*n)s=s+NN[k-1]*e;s=s-2*(k-1)*(y(k-1)*e);
    Delta=Delta+up(ab(s))*pow(radiusOne,k-n-1);}
  A Ymax=0;for(int k=0;k<=n;k++)Ymax=Ymax+up(ab(Y[k]))*pow(radiusOne,k);Ymax=up(Ymax);
  const A Emax=q(1,10),K=up(1+2*Ymax+1+Emax);
  if(!(K<n-2)){o.why="far K";return o;}
  A E1=up(Delta*pow(radiusOne,n-1)/(n-1-K));if(!(E1<Emax)){o.why="far E";return o;}
  const Z ei=exp(Z(0,pi()/4)),w1=conj(ei)*radiusOne;
  Z Y1=0;for(int k=n;k>=0;k--)Y1=Y1*w1+Y[k];
  // ln|S(w1)| = -3 ln|w1+e| + 3/2 ln(1+pe+te^2) + 1/2 ln(1+P+^-2) - Re int (Y-3)/(w+e)
  std::vector<Z> Pi(n);Pi[n-1]=Y[n];for(int k=n-1;k>=1;k--)Pi[k-1]=Y[k]-Pi[k]*e; // synthetic division by (w+e)
  Z J=0;for(int k=n-1;k>=0;k--)J=J*w1+Pi[k]/(k+1);J=J*w1;
  A X0=1+p*e+t*sq(e);if(!(0<X0)){o.why="P+";return o;}
  A lead=up(Delta*pow(up(e),n+1)); // |Ytilde(-e)-3| ; times |ln((w1+e)/e)| <= ln((radiusOne+e)/e)+pi/4, bounded with e ln(1/e)<=1
  A Jerr=up(lead*(1+0)*0);{A eu=up(e);if(0<eu)Jerr=up(Delta*pow(eu,n)*(1+eu*(1+log(1+up(radiusOne+eu)))));}
  Jerr=Jerr+up(E1/(n-1));
  A lnS=-3*log(ab(w1+Z(e)))+3*log(X0)/2+log(1+sq(sq(e)/X0))/2-J.re();lnS=err(lnS,up(Jerr));
  Z v=w1*Y1/(w1+Z(e));A rad=up(E1);            // |w/g|<=1
  // --- inner part: centre trajectory in double arithmetic, radius in balls
  const double L1=log(rho1),L0=log(rho0),h=(L1-L0)/NS;const double de=dbl(eps),dt=dbl(t),dp=dbl(p),db=dbl(be);const cd ic(0,1),eic=std::exp(cd(0,M_PI/4));
  auto F=[&](double L,cd v)->cd{cd ze=std::exp(L)*eic,k=1.+de*ze/2.,z=ze/k,q=ze/k/k,ez=(1.-de*ze/2.)/k;return -(v*v+(ic*(dt+dp*z+z*z)-2.*ez)*v+q*(db-3.*ic*(z+dp/2)));};
  cd vc(dbl(v.re()),dbl(v.im()));
  rad=up(rad+up(ab(v-fromc(vc))));
  Z It=0;A Ierr=0;const A hh=fromd(h),half=hh/2;
  for(int j=0;j<NS;j++){
    double La=L1-j*h,Lb=La-h;const int sub=(std::exp(2*La)*h>1.5)?4:2;cd x=vc;double dh=-h/sub;
    for(int s=0;s<sub;s++){double L=La+s*dh;cd k1=F(L,x),k2=F(L+dh/2,x+dh/2*k1),k3=F(L+dh/2,x+dh/2*k2),k4=F(L+dh,x+dh*k3);x+=dh/6*(k1+2.*k2+2.*k3+k4);}
    cd v1=vc,v0=x,d1=F(La,v1),d0=F(Lb,v0); // v0 at Lb (left end), v1 at La
    cd m0=(v0+v1)/2.+h*(d0-d1)/8.,m1=1.5*(v1-v0)/h-(d0+d1)/4.,m2=(d1-d0)/h,m3=12.*(v0-v1)/(h*h*h)+6.*(d0+d1)/(h*h);
    // the piecewise cubic is DEFINED by the exact binary numbers v0,v1,d0,d1; its Taylor data at the centre are recomputed in balls
    Z V0=fromc(v0),V1=fromc(v1),G0=fromc(d0),G1=fromc(d1);
    Z c0=(V0+V1)/2+(G0-G1)*hh/8,c1=(V1-V0)*3/(2*hh)-(G0+G1)/4,c2=(G1-G0)/hh,c3=(V0-V1)*12/(hh*hh*hh)+(G0+G1)*6/(hh*hh);
    auto data=[&](const Z&ze,Z&z,Z&qq,Z&ez,Z&P){Z k=1+ze*e;Z ik=1/k;z=ze*ik;qq=z*ik;ez=(1-ze*e)*ik;P=Z(t)+z*p+z*z;};
    A Lc=fromd(La)-half;Z zc=ei*exp(Lc),z,qq,ez,P;data(zc,z,qq,ez,P);
    Z Jc=I*P-2*ez,C=Z(be)-3*I*(z+Z(p)/2),K0=qq*C,Pp=(Z(p)+2*z)*qq,Jp=I*Pp+2*eps*qq,Kp=ez*qq*C-3*I*qq*qq;
    Z df0=c1+c0*c0+Jc*c0+K0,df1=c2+2*c0*c1+Jp*c0+Jc*c1+Kp;
    // second derivative on the whole step
    A sb=hull(-half,half);Z zi=ei*exp(Lc+sb),z2,q2,ez2,P2;data(zi,z2,q2,ez2,P2);
    Z J2=I*P2-2*ez2,Cc=Z(be)-3*I*(z2+Z(p)/2),Pa=(Z(p)+2*z2)*q2,Jpa=I*Pa+2*eps*q2,Ppp=2*q2*q2+Pa*ez2,Jpp=I*Ppp+2*eps*ez2*q2;
    Z Kpp=(ez2*ez2*q2-eps*q2*q2)*Cc-9*I*ez2*q2*q2;
    Z vb=c0+c1*sb+c2*sq(sb)/2+c3*(sb*sq(sb))/6,vb1=c1+c2*sb+c3*sq(sb)/2,vb2=c2+c3*sb;
    Z df2=c3+2*vb1*vb1+2*vb*vb2+Jpp*vb+2*Jpa*vb1+J2*vb2+Kpp;
    A def=up(ab(df0)+ab(df1)*half+ab(df2)*sq(half)/2);
    A mu0=up((2*vb+J2).re());
    // radius: d|E|/dtau <= (mu0+|E|)|E| + def ; bootstrap |E|<=Eb on the step
    A Eb=up(rad*q(11,10)+def*hh+pow(A(10),-9));bool good=false;A nr;
    for(int it=0;it<12;it++){A mu=up(mu0+Eb),ex=exp(mu*hh);A g=arb_contains_zero(mu.a)||ab(mu)<q(1,1000)?A(hh*exp(ab(mu)*hh)):A((ex-1)/mu);nr=up(ex*rad+def*up(g));A mx=hi(rad,nr);if(mx<Eb||!(Eb<mx)){good=true;break;}Eb=up(mx*q(21,20)+pow(A(10),-12));}
    if(!good||!(Eb<20)){o.why="radius";return o;}
    It=It+(V0+4*c0+V1)*hh/6;Ierr=Ierr+hh*hi(rad,nr);rad=nr;vc=v0;double rr=dbl(rad);if(rr>o.maxrad)o.maxrad=rr;
  }
  // --- last piece 0<rho<=rho0
  A r0=exp(fromd(L1)-NS*hh);A V=up(ab(fromc(vc))+rad),ku=up((ab(Z(be))+3*(r0+ab(Z(p))/2))*q(101,100)); // |K|<=ku*rho
  if(!(V+up(ab(t))*0+r0*(ab(p)+r0+2*eps)+0<q(1,2))){o.why="end";return o;}
  Ierr=Ierr+up(V/q(3,2)+2*ku*r0);
  A ln0=err(lnS-It.re(),up(Ierr));o.lnS2=2*ln0;o.thr=thermfull(t);A t2=up(sq(hi(ab(low(t)),ab(up(t))))),tl=arb_contains_zero(t.a)?A(0):low(sq(hi(low(ab(t)),0)));
  A S2=exp(2*ln0);o.D=hull(low(S2)/(1+t2),up(S2)/(1+tl))-o.thr;o.ok=arb_is_finite(o.D.a);return o;
}
