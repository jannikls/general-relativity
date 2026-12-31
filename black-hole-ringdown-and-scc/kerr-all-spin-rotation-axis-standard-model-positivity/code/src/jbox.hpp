#pragma once
// Enclosure of D on a box (a,u) x qhat: centre trajectory + tangents in a and u + second-order remainder. All bounds in balls.
#include "dbox.hpp"
struct J3{Z c[3];J3(){} J3(const Z&x){c[0]=x;} J3(int k){c[0]=Z(k);} J3(const A&x){c[0]=Z(x);} J3(const Z&x,const Z&y){c[0]=x;c[1]=y;}};
inline J3 operator+(const J3&x,const J3&y){J3 r;for(int i=0;i<3;i++)r.c[i]=x.c[i]+y.c[i];return r;}
inline J3 operator-(const J3&x,const J3&y){J3 r;for(int i=0;i<3;i++)r.c[i]=x.c[i]-y.c[i];return r;}
inline J3 operator*(const J3&x,const J3&y){J3 r;r.c[0]=x.c[0]*y.c[0];r.c[1]=x.c[0]*y.c[1]+x.c[1]*y.c[0];r.c[2]=x.c[0]*y.c[2]+x.c[1]*y.c[1]+x.c[2]*y.c[0];return r;}
inline J3 inv(const J3&x){J3 r;r.c[0]=1/x.c[0];r.c[1]=-(x.c[1]*r.c[0]*r.c[0]);r.c[2]=-((x.c[1]*r.c[1]+x.c[2]*r.c[0])*r.c[0]);return r;}
inline J3 operator/(const J3&x,const J3&y){return x*inv(y);}
inline J3 jsqrt(const J3&x){J3 r;acb_sqrt(r.c[0].a,x.c[0].a,prec);r.c[1]=x.c[1]/(2*r.c[0]);r.c[2]=(x.c[2]-r.c[1]*r.c[1])/(2*r.c[0]);return r;}
inline J3 jlog(const J3&x){J3 r;acb_log(r.c[0].a,x.c[0].a,prec);r.c[1]=x.c[1]/x.c[0];r.c[2]=x.c[2]/x.c[0]-r.c[1]*r.c[1]/2;return r;}
inline J3 operator*(int k,const J3&x){return J3(k)*x;}
struct Par{J3 e,t,p,b;};
inline Par params(const J3&a,const J3&u,const J3&Q){J3 d=jsqrt(1-a*a),k0=2/(1+d),su=jsqrt(u*d);Par P;P.e=a/su;P.t=(k0*u-2*a)/d;P.p=k0*a*jsqrt(u/d);P.b=(a*(Q-2)-6*u)/(2*su);return P;}
struct Far{J3 v,lnS,W;A Delta,Ymax,rw,tail,atMinusE;bool ok;std::vector<J3> Y;};
inline Far far(const Par&P,int n,const Z&g1,bool elog){ // jets of v(w1) and ln S(w1) from the Taylor polynomial at the outer horizon
  Far F;const J3 i1(I);J3 e=P.e/J3(2),t=P.t,p=P.p,be=P.b,e2=e*e;
  J3 B0=i1*(1+p*e+t*e2)+e2,B1=i1*(p+2*t*e),B2=i1*t-1;std::vector<J3> Y(n+1),NN;
  auto y=[&](int j)->J3{return j>=0&&j<=n?Y[j]:J3(0);};
  auto Nk=[&](int k){J3 s(0);for(int j=std::max(0,k-n);j<=k&&j<=n;j++)s=s+Y[j]*Y[k-j];if(k<=n)s=s-Y[k];return s;};
  auto rest=[&](int k){J3 s=B1*y(k-1)+B2*y(k-2);if(k>=2)s=s+NN[k-2]-(k-2)*y(k-2);if(k>=1&&k-1<(int)NN.size())s=s+NN[k-1]*e-(2*(k-1))*(y(k-1)*e);return s;};
  J3 i3(3*I);
  for(int k=0;k<=n;k++){J3 R(0);if(k==0)R=i3*(1+p*e/J3(2))-be*e;if(k==1)R=i3*p/J3(2)-be;Y[k]=(R-rest(k))/(B0-k*e2);NN.push_back(Nk(k));}
  for(int k=n+1;k<=2*n;k++)NN.push_back(Nk(k));
  J3 G1(g1),W=G1-e;const A radiusOne=up(ab(W.c[0]));F.W=W;F.rw=radiusOne;F.ok=arb_is_positive(low(W.c[0].re()).a);
  F.ok=F.ok && W.c[0].im()<0 && 0<(1+p*e+t*e2).c[0].re();
  F.Delta=0; F.atMinusE=0;
  for(int k=n+1;k<=2*n+2;k++){
    A v=up(ab(rest(k).c[0]));
    F.Delta=F.Delta+v*pow(radiusOne,k-n-1);
    F.atMinusE=F.atMinusE+v*pow(up(ab(e.c[0])),k-1);
  }
  F.Ymax=0;for(int k=0;k<=n;k++)F.Ymax=up(F.Ymax+up(ab(Y[k].c[0]))*pow(radiusOne,k));
  J3 Y1(0);for(int k=n;k>=0;k--)Y1=Y1*W+Y[k];
  F.v=Y1;J3 X0=1+p*e+t*e2,q0=e2/X0,Jt(0),half3=J3(3)*jlog(X0)/J3(2)+jlog(1+q0*q0)/J3(2);
  if(!elog){std::vector<J3> Pi(n);Pi[n-1]=Y[n];for(int k=n-1;k>=1;k--)Pi[k-1]=Y[k]-Pi[k]*e; // Y-3=(w+e)Pi+(Y(-e)-3), last term charged in Jerr
    for(int k=n-1;k>=0;k--)Jt=Jt*W+Pi[k]/J3(k+1);Jt=Jt*W;F.lnS=J3(-3)*jlog(G1)+half3-Jt;}
  else{ // ln|S(z_+)| - int Y/(w+e): geometric series of 1/(w+e), |W/e|<=7/10
    J3 ie=inv(e),x=W*ie,dummy_(0);const int NT=90;(void)dummy_;
    std::vector<J3> d(NT);
    // coefficients of Y/(w+e) by the recursion e d_k = Y_k - d_{k-1}
    for(int k=0;k<NT;k++)d[k]=(y(k)-(k?d[k-1]:J3(0)))*ie;
    for(int k=NT-1;k>=0;k--)Jt=Jt*W+d[k]/J3(k+1);Jt=Jt*W;
    A rt=up(ab(x.c[0]));F.ok=F.ok&&rt<q(7,10);F.tail=up(F.Ymax*pow(rt,NT-n)/(1-rt)*2);
    F.lnS=J3(-3)*jlog(e)+half3-Jt;}
  F.Y=Y;return F;}
// theta V = -(V^2 + J V + K), theta = z d/dz, V = z S'/S, z on the fixed ray arg z = pi/4
inline void coef(const Par&P,const J3&z,J3&J,J3&K){J3 k=inv(1-P.e*z/J3(2)),i1(I),i3(3*I);J=(i1*(P.t+P.p*z+z*z)-1+P.e*z)*k-1;K=z*(P.b-i3*(z+P.p/J3(2)))*k;}
inline DOut jbox(const A&a0,const A&a1,const A&u0,const A&u1,const A&Q,int n,double rw,double psi,bool elog,double step=.02){
  DOut o;o.ok=false;o.maxrad=0;o.why="";const A am=mid((a0+a1)/2),um=mid((u0+u1)/2),Qm=mid(Q),wa=up(hi(a1-am,am-a0)),wu=up(hi(u1-um,um-u0)),wq=up(radius(Q)+pow(A(10),-30)),one=hull(A(-1),A(1));
  const A sa=one*wa,su_=one*wu;A abx=am+sa;if(arb_contains_negative(abx.a))abx=hull(A(0),up(a1));
  Par Pa=params(J3(Z(am),Z(1)),J3(Z(um)),J3(Z(Qm))),Pu=params(J3(Z(am)),J3(Z(um),Z(1)),J3(Z(Qm)));
  Par Pb=params(J3(Z(abx),Z(sa)),J3(Z(um+su_),Z(su_)),J3(Z(Q)));
  A db=up(ab((J3(Z(abx))/(2*jsqrt(J3(Z(um+su_))*jsqrt(1-J3(Z(abx))*J3(Z(abx)))))).c[0]))*wq;
  // path in L=ln z: z1=1/(w1+e) -> 1.5 e^{i pi/3} (straight in L) -> 0.002 e^{i pi/3}. Nodes are exact doubles.
  const double ec=dbl(Pa.e.c[0].re())/2;const cd LL1=-std::log(std::polar(rw,-psi*M_PI/180)+ec);const double phin=1.0472;std::vector<cd> nodes;{cd Lm(std::log(1.5),phin);int n1=(int)std::ceil(std::abs(LL1-Lm)/step);for(int i=0;i<n1;i++)nodes.push_back(LL1+(Lm-LL1)*(double)i/(double)n1);double x=std::log(1.5);while(x>std::log(.3)){nodes.push_back(cd(x,phin));x-=step;}while(x>std::log(.002)){nodes.push_back(cd(x,phin));x-=2.5*step;}nodes.push_back(cd(x,phin));}
  const Z g1=exp(-fromc(nodes[0]));Far Fa=far(Pa,n,g1,elog),Fu=far(Pu,n,g1,elog),Fb=far(Pb,n,g1,elog);
  Par Pq=Pb;for(auto x:{&Pq.e,&Pq.t,&Pq.p,&Pq.b}){x->c[1]=Z(0);x->c[2]=Z(0);}Pq.b.c[1]=Z(1);Far Fq=far(Pq,n,g1,elog);
  if(!Fb.ok){o.why="Re w";return o;}
  const A Emax=q(1,10),K0=up(2+2*Fb.Ymax+Emax),radiusOne=Fb.rw;if(!(K0<n-2)){o.why="far K";return o;}
  A E1=up(Fb.Delta*pow(radiusOne,n-1)/(n-1-K0));if(!(E1<Emax)){o.why="far E";return o;}
  A Jerr=E1/(n-1);if(elog)Jerr=Jerr+Fb.tail;else Jerr=Jerr+radiusOne*Fb.atMinusE;
  if(!(0<(1+Pb.p.c[0]*Pb.e.c[0]/2).re())){o.why="P+";return o;}
  A rad=up(E1+ab(Fb.v.c[2])+ab(Fq.v.c[1])*db);A lnC=Fa.lnS.c[0].re(),lnA=Fa.lnS.c[1].re(),lnU=Fu.lnS.c[1].re(),ln2=up(Jerr+ab(Fb.lnS.c[2])+ab(Fq.lnS.c[1])*db);
  const cd ic(0,1);const int NS=nodes.size()-1;
  auto g=[&](const Par&P,int k){int i=0;std::array<double,4> r;for(auto x:{&P.e,&P.t,&P.p,&P.b})r[i++]=dbl(x->c[k].re());return r;};
  auto c0_=g(Pa,0),ga=g(Pa,1),gu=g(Pu,1);const double de=c0_[0],dt=c0_[1],dp=c0_[2],dbb=c0_[3];
  typedef std::array<cd,3> V3;
  auto F=[&](cd L,const V3&v)->V3{cd z=std::exp(L),k=1./(1.-de*z/2.),B=ic*(dt+dp*z+z*z)-1.+de*z,J=B*k-1.,C=dbb-3.*ic*(z+dp/2),K=z*C*k;V3 r;r[0]=-(v[0]*v[0]+J*v[0]+K);
    cd fe=v[0]*(z*k+B*k*k*z/2.)+z*C*k*k*z/2.,ft=ic*k*v[0],fp=ic*z*k*v[0]-1.5*ic*z*k,fb=z*k;const std::array<double,4>*G[2]={&ga,&gu};
    for(int m=0;m<2;m++)r[m+1]=-((2.*v[0]+J)*v[m+1]+fe*(*G[m])[0]+ft*(*G[m])[1]+fp*(*G[m])[2]+fb*(*G[m])[3]);return r;};
  auto c2d=[&](const Z&x){return cd(dbl(x.re()),dbl(x.im()));};
  V3 vc={c2d(Fa.v.c[0]),c2d(Fa.v.c[1]),c2d(Fu.v.c[1])};
  rad=up(rad+ab(Fa.v.c[0]-fromc(vc[0]))+ab(Fa.v.c[1]-fromc(vc[1]))*wa+ab(Fu.v.c[1]-fromc(vc[2]))*wu);
  Z It[3];A Ierr=0;const A half=q(1,2),sb=hull(-half,half);
  for(int j=0;j<NS;j++){
    // step from node j (s=+1/2) to node j+1 (s=-1/2): L=Lc+s*chi, dV/ds=-chi(V^2+JV+K)
    const cd La=nodes[j],Lb=nodes[j+1],hd=La-Lb;const Z chi=fromc(La)-fromc(Lb),Lc=(fromc(La)+fromc(Lb))/2;const A ch=up(ab(chi));
    const int sub=(std::exp(2*La.real())*std::abs(hd)>1.5)?4:2;V3 x=vc;const cd dh=-hd/(double)sub;
    auto ax=[&](const V3&x,cd s,const V3&k){V3 r;for(int m=0;m<3;m++)r[m]=x[m]+s*k[m];return r;};
    for(int s=0;s<sub;s++){cd L=La+(double)s*dh;V3 k1=F(L,x),k2=F(L+dh/2.,ax(x,dh/2.,k1)),k3=F(L+dh/2.,ax(x,dh/2.,k2)),k4=F(L+dh,ax(x,dh,k3));for(int m=0;m<3;m++)x[m]+=dh/6.*(k1[m]+2.*k2[m]+2.*k3[m]+k4[m]);}
    V3 d1=F(La,vc),d0=F(Lb,x);Z c[3][4]; // cubic in s defined by exact doubles: end values and end s-derivatives (chi times d)
    for(int m=0;m<3;m++){Z V0=fromc(x[m]),V1=fromc(vc[m]),G0=fromc(d0[m]*hd),G1=fromc(d1[m]*hd);c[m][0]=(V0+V1)/2+(G0-G1)/8;c[m][1]=(V1-V0)*q(3,2)-(G0+G1)/4;c[m][2]=G1-G0;c[m][3]=(V0-V1)*12+(G0+G1)*6;It[m]=It[m]+chi*(V0+4*c[m][0]+V1)/6;}
    Z zc=exp(Lc),zi=exp(Lc+chi*sb);J3 z(zc),J,Kk;const A w[3]={A(1),sa,su_};
    coef(Pa,z,J,Kk);Z df0=c[0][1]+chi*(c[0][0]*c[0][0]+J.c[0]*c[0][0]+Kk.c[0]),Ta=c[1][1]+chi*((2*c[0][0]+J.c[0])*c[1][0]+J.c[1]*c[0][0]+Kk.c[1]);
    coef(Pu,z,J,Kk);Z Tu=c[2][1]+chi*((2*c[0][0]+J.c[0])*c[2][0]+J.c[1]*c[0][0]+Kk.c[1]);
    coef(Pb,z,J,Kk);Z dv=c[1][0]*sa+c[2][0]*su_;J3 vb(c[0][0]+dv,dv);J3 S=vb*vb+J*vb+Kk;A def=ab(df0)+ab(Ta)*wa+ab(Tu)*wu+ch*(ab(S.c[2])+up(ab((z*inv(1-J3(Pb.e.c[0])*z/J3(2))).c[0]))*db);
    Par P0;P0.e=J3(Pb.e.c[0]);P0.t=J3(Pb.t.c[0]);P0.p=J3(Pb.p.c[0]);P0.b=J3(Pb.b.c[0]);J3 X(chi);
    J3 zl;zl.c[0]=zc;zl.c[1]=chi*zc;zl.c[2]=chi*chi*zc/2;Z a0_=0,a1_=0,a2_=0;for(int m=0;m<3;m++){a0_=a0_+c[m][0]*w[m];a1_=a1_+c[m][1]*w[m];a2_=a2_+c[m][2]*w[m];}
    coef(P0,zl,J,Kk);J3 vl(a0_,a1_);vl.c[2]=a2_/2;J3 dl=X*(vl*vl+J*vl+Kk);Z f1=a2_+dl.c[1];
    Z b0=0,b1=0,b2=0,b3=0;for(int m=0;m<3;m++){b0=b0+(c[m][0]+c[m][1]*sb+c[m][2]*sq(sb)/2+c[m][3]*(sb*sq(sb))/6)*w[m];b1=b1+(c[m][1]+c[m][2]*sb+c[m][3]*sq(sb)/2)*w[m];b2=b2+(c[m][2]+c[m][3]*sb)*w[m];b3=b3+c[m][3]*w[m];}
    zl.c[0]=zi;zl.c[1]=chi*zi;zl.c[2]=chi*chi*zi/2;coef(P0,zl,J,Kk);J3 vi(b0,b1);vi.c[2]=b2/2;J3 di=X*(vi*vi+J*vi+Kk);Z df2=b3+2*di.c[2];
    def=up(def+ab(f1)*half+ab(df2)*sq(half)/2);A mu0=up((chi*(2*b0+J.c[0])).re());
    A Eb=up(rad*q(11,10)+def+pow(A(10),-9)),nr;bool good=false;
    for(int it=0;it<12;it++){A mu=up(mu0+ch*Eb),ex=exp(mu);A gg=ab(mu)<q(1,1000)?A(exp(ab(mu))):A((ex-1)/mu);nr=up(ex*rad+def*up(gg));if(hi(rad,nr)<Eb){good=true;break;}Eb=up(hi(rad,nr)*q(21,20)+pow(A(10),-12));}
    if(!good||!(Eb<20)){o.why="radius";return o;}
    Ierr=up(Ierr+ch*hi(rad,nr));rad=nr;vc=x;double rr=dbl(rad);if(rr>o.maxrad)o.maxrad=rr;}
  // last piece 0<|z|<=rho0: inward growth rate of |V| at most -3/2 there, |K|<=ku |z|
  A r0=exp(fromd(nodes[NS].real())),V=up(ab(fromc(vc[0]))+ab(fromc(vc[1]))*wa+ab(fromc(vc[2]))*wu+rad),pb=up(ab(Pb.p.c[0])),eb=up(ab(Pb.e.c[0])),tb=up(ab(Pb.t.c[0])),ku=up((ab(Pb.b.c[0])+db+3*(r0+pb/2))*q(101,100));
  A den=1-r0*eb/2;
  if(!(q(100,101)<den && V+ku*r0+r0*(pb+r0+eb*(1+tb)/2)/den<q(1,2))){o.why="end";return o;}
  Ierr=Ierr+up(V/q(3,2)+2*ku*r0);
  if(getenv("DIAG")){auto P=[](const char*s,const A&x){printf("%s %.3g  ",s,dbl(up(x)));};P("E1",E1);P("Jerr",Jerr);P("dv2",ab(Fb.v.c[2]));P("dvq",ab(Fq.v.c[1])*db);P("lnS2",ab(Fb.lnS.c[2]));P("lnSq",ab(Fq.lnS.c[1])*db);P("Ierr",Ierr);P("lin_a",ab(lnA-It[1].re())*wa);P("lin_u",ab(lnU-It[2].re())*wu);puts("");}
  A ln0=lnC-It[0].re();ln0=err(ln0,up(ab(lnA-It[1].re())*wa+ab(lnU-It[2].re())*wu+ln2+Ierr));
  A t=Pb.t.c[0].re();{A tc=Pa.t.c[0].re();t=err(tc,up(ab(Pa.t.c[1])*wa+ab(Pu.t.c[1])*wu+ab(Pb.t.c[2])));}
  o.lnS2=2*ln0;o.thr=thermfull(t);A t2=up(sq(hi(ab(low(t)),ab(up(t))))),tl=arb_contains_zero(t.a)?A(0):low(sq(low(ab(t))));A S2=exp(2*ln0);
  o.D=hull(low(S2)/(1+t2),up(S2)/(1+tl))-o.thr;o.ok=arb_is_finite(o.D.a);return o;}
