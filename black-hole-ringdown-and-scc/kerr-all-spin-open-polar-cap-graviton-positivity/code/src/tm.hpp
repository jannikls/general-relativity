#pragma once
// Taylor models in 4 normalised parameters |delta_i|<=1 (eps,p,t,beta), total degree <=ND, coefficients acb balls, remainder mag_t (rigorous upward rounding).
#include "dbox.hpp"
#include <memory>
#ifndef ND
#define ND 4
#endif
struct Tab{int n;std::vector<std::array<int,4>> m;std::vector<int> dg;std::vector<std::vector<std::pair<int,int>>> pr;
 Tab(){for(int d=0;d<=ND;d++)for(int a=d;a>=0;a--)for(int b=d-a;b>=0;b--)for(int c=d-a-b;c>=0;c--){m.push_back({a,b,c,d-a-b-c});dg.push_back(d);}n=m.size();pr.resize(n);
  auto id=[&](std::array<int,4> x){for(int i=0;i<n;i++)if(m[i]==x)return i;return -1;};
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(dg[i]+dg[j]<=ND){std::array<int,4> s;for(int k=0;k<4;k++)s[k]=m[i][k]+m[j][k];pr[id(s)].push_back({i,j});}}};
inline const Tab TB;constexpr int NMX=ND==2?15:ND==3?35:ND==4?70:ND==5?126:210;
struct Mg{mag_t m;Mg(){mag_init(m);}Mg(const Mg&o){mag_init(m);mag_set(m,o.m);}Mg(double x){mag_init(m);mag_set_d(m,x);}Mg&operator=(const Mg&o){mag_set(m,o.m);return *this;}~Mg(){mag_clear(m);}};
inline Mg operator+(const Mg&x,const Mg&y){Mg r;mag_add(r.m,x.m,y.m);return r;} inline Mg operator*(const Mg&x,const Mg&y){Mg r;mag_mul(r.m,x.m,y.m);return r;}
inline Mg mabs(const Z&z){Mg r;acb_get_mag(r.m,z.a);return r;} inline Mg mabs(const A&z){Mg r;arb_get_mag(r.m,z.a);return r;}
inline A toA(const Mg&x){A r;arf_set_mag(arb_midref(r.a),x.m);return r;} inline double md(const Mg&x){return mag_get_d(x.m);}
struct TM{acb_ptr c;Mg e;TM(){c=_acb_vec_init(TB.n);}TM(const TM&o){c=_acb_vec_init(TB.n);_acb_vec_set(c,o.c,TB.n);e=o.e;}TM(const Z&z){c=_acb_vec_init(TB.n);acb_set(c,z.a);}TM(int k){c=_acb_vec_init(TB.n);acb_set_si(c,k);}
 TM&operator=(const TM&o){if(this!=&o){_acb_vec_set(c,o.c,TB.n);e=o.e;}return *this;}~TM(){_acb_vec_clear(c,TB.n);}
 Z c0()const{Z r;acb_set(r.a,c);return r;}
 void nrm(Mg*N)const{mag_t t;mag_init(t);for(int d=0;d<=ND;d++)N[d]=Mg();for(int i=0;i<TB.n;i++){acb_get_mag(t,c+i);mag_add(N[TB.dg[i]].m,N[TB.dg[i]].m,t);}mag_clear(t);}
 Mg norm()const{Mg N[ND+1],s=e;nrm(N);for(int d=0;d<=ND;d++)s=s+N[d];return s;}
 Mg norm1()const{Mg N[ND+1],s=e;nrm(N);for(int d=1;d<=ND;d++)s=s+N[d];return s;}};
inline TM var(const A&c,const A&w,int k){TM r;acb_set_arb(r.c,c.a);for(int i=0;i<TB.n;i++)if(TB.dg[i]==1&&TB.m[i][k]==1)acb_set_arb(r.c+i,w.a);return r;}
inline TM operator+(const TM&x,const TM&y){TM r;_acb_vec_add(r.c,x.c,y.c,TB.n,prec);r.e=x.e+y.e;return r;}
inline TM operator-(const TM&x,const TM&y){TM r;_acb_vec_sub(r.c,x.c,y.c,TB.n,prec);r.e=x.e+y.e;return r;}
inline TM operator*(const Z&s,const TM&x){TM r;_acb_vec_scalar_mul(r.c,x.c,TB.n,s.a,prec);r.e=mabs(s)*x.e;return r;}
inline TM operator*(const TM&x,const TM&y){TM r;static thread_local std::vector<acb_struct> u(4096),v(4096);
 for(int k=0;k<TB.n;k++){int l=0;for(auto&p:TB.pr[k]){if(acb_is_zero(x.c+p.first)||acb_is_zero(y.c+p.second))continue;u[l]=x.c[p.first];v[l]=y.c[p.second];l++;}if(l)acb_dot(r.c+k,NULL,0,u.data(),1,v.data(),1,l,prec);}
 Mg X[ND+1],Y[ND+1];x.nrm(X);y.nrm(Y);Mg T[ND+2],o,sx,sy;for(int d=ND;d>=0;d--)T[d]=T[d+1]+Y[d];for(int d=1;d<=ND;d++)o=o+X[d]*T[ND-d+1];for(int d=0;d<=ND;d++)sx=sx+X[d];sy=T[0];r.e=o+x.e*(sy+y.e)+y.e*sx;return r;}
inline TM nil(const TM&x){TM r=x;acb_zero(r.c);return r;}
inline bool small1(const Mg&q){return md(q)<.95;}
inline Mg geo(const Mg&q,int n){A a=toA(q);return mabs(up(pow(a,n)/(1-a)));} // sum_{k>=n} q^k
struct TMerr{};
inline TM inv(const TM&x){Z i=1/x.c0();TM q=nil(Z(-1)*i*x);Mg n=q.norm();if(!small1(n))throw TMerr();TM r(1);for(int k=0;k<ND;k++)r=TM(1)+q*r;r.e=r.e+geo(n,ND+1);return i*r;}
inline TM tlog(const TM&x){Z c=x.c0(),i=1/c,l;acb_log(l.a,c.a,prec);TM q=nil(i*x);Mg n=q.norm();if(!small1(n))throw TMerr();TM r(0);for(int k=ND;k>=1;k--)r=q*(TM(Z(A(k%2?1:-1)/k))+r);r.e=r.e+geo(n,ND+1);return TM(l)+r;}
inline TM texp(const TM&x){Z c=exp(x.c0());TM q=nil(x);A n=toA(q.norm());TM r(1);for(int k=ND+3;k>=1;k--)r=TM(1)+Z(A(1)/k)*(q*r);A f=1;for(int k=2;k<=ND+4;k++)f=f*k;r.e=r.e+mabs(up(pow(n,ND+4)/f*exp(n)));return c*r;}
// doubles, for the approximate trajectory only
typedef std::array<cd,NMX> TD;
inline TD todbl(const TM&x){TD r{};for(int i=0;i<TB.n;i++){Z z;acb_set(z.a,x.c+i);r[i]=cd(dbl(z.re()),dbl(z.im()));}return r;}
inline TM fromTD(const TD&x){TM r;for(int i=0;i<TB.n;i++)acb_set_d_d(r.c+i,x[i].real(),x[i].imag());return r;}
inline TD mulD(const TD&x,const TD&y){TD r{};for(int k=0;k<TB.n;k++)for(auto&p:TB.pr[k])r[k]+=x[p.first]*y[p.second];return r;}
inline TD lin(cd a,const TD&x,cd b,const TD&y){TD r;for(int i=0;i<TB.n;i++)r[i]=a*x[i]+b*y[i];return r;}
constexpr int KT=5;
struct TJ{TM c[KT];Mg r;};
inline Mg half(int k){return Mg(std::ldexp(1.,-k));}
inline Mg njet(const TJ&x){Mg s=x.r;for(int k=0;k<KT;k++)s=s+x.c[k].norm()*half(k);return s;}
inline TJ mulJ(const TJ&x,const TJ&y,int dx=KT-1,int dy=KT-1){TJ r;Mg a[KT],b[KT],o;for(int k=0;k<=dx;k++)a[k]=x.c[k].norm();for(int k=0;k<=dy;k++)b[k]=y.c[k].norm();Mg sa=x.r,sb;for(int k=0;k<=dx;k++)sa=sa+a[k]*half(k);for(int k=0;k<=dy;k++)sb=sb+b[k]*half(k);
 for(int i=0;i<=dx;i++)for(int j=0;j<=dy;j++){if(i+j<KT)r.c[i+j]=r.c[i+j]+x.c[i]*y.c[j];else o=o+a[i]*b[j]*half(i+j);}r.r=o+x.r*sb+y.r*sa;return r;}
struct DO{A low;double Dc=0,sumc=0,rad=0;bool ok=false;const char*why="";};
inline DO dtmP(const TM&ep,const TM&p,const TM&t,const TM&be,int n,double rw,double psi,double phin,double step=.025,double rend=.0004){
 DO o;o.ok=false;o.why="";o.rad=0;const Z i1=I,i3=3*I,hf=Z(A(1)/2);const TM e=hf*ep,e2=e*e;const double tm=md(t.norm());const A epc=ep.c0().re();
 const double ec=dbl(epc)/2;const cd LL1=-std::log(std::polar(rw,-psi*M_PI/180)+ec);std::vector<cd> nd;{cd Lm(std::log(1.5),phin);int n1=(int)std::ceil(std::abs(LL1-Lm)/step);for(int i=0;i<n1;i++)nd.push_back(LL1+(Lm-LL1)*(double)i/(double)n1);double x=std::log(1.5);while(x>std::log(.3)){nd.push_back(cd(x,phin));x-=step;}while(x>std::log(rend)){nd.push_back(cd(x,phin));x-=2.5*step;}nd.push_back(cd(x,phin));}
 const Z g1=exp(-fromc(nd[0]));
 // far part
 const TM te=t*e,pe=p*e,B0=i1*(TM(1)+pe+te*e)+e2,B1=i1*(p+Z(2)*te),B2=i1*t-TM(1);std::vector<TM> Y(n+1),NN;
 auto y=[&](int j)->TM{return j>=0&&j<=n?Y[j]:TM(0);};auto Nk=[&](int k){TM s;for(int j=std::max(0,k-n);j<=k&&j<=n;j++)s=s+Y[j]*Y[k-j];if(k<=n)s=s-Y[k];return s;};
 auto rest=[&](int k){TM s=B1*y(k-1)+B2*y(k-2);if(k>=2)s=s+NN[k-2]-Z(k-2)*y(k-2);if(k>=1&&k-1<(int)NN.size())s=s+(NN[k-1]-Z(2*(k-1))*y(k-1))*e;return s;};
 for(int k=0;k<=n;k++){TM R;if(k==0)R=i3*(TM(1)+hf*pe)-be*e;if(k==1)R=i3*hf*p-be;Y[k]=(R-rest(k))*inv(B0-Z(k)*e2);NN.push_back(Nk(k));}
 for(int k=n+1;k<=2*n;k++)NN.push_back(Nk(k));
 const TM W=TM(g1)-e;const A rFirst=toA(W.norm());{A x=W.c0().re();if(!(0<low(x-toA(W.norm1())))){o.why="Re w";return o;}}
 A De=0,Ym=0;for(int k=n+1;k<=2*n+2;k++)De=De+toA(rest(k).norm())*pow(rFirst,k-n-1);for(int k=0;k<=n;k++)Ym=up(Ym+toA(Y[k].norm())*pow(rFirst,k));
 const A Emax=q(1,10),K0=up(2+2*Ym+Emax);if(!(K0<n-2)){o.why="far K";return o;}A E1=up(De*pow(rFirst,n-1)/(n-1-K0));if(!(E1<Emax)){o.why="far E";return o;}
 A eu=toA(e.norm()),Je=E1/(n-1);
 // The log residue is the defect at -e divided by i. Bound the polynomial there too.
 if(0<eu){A De2=0;for(int k=n+1;k<=2*n+2;k++)De2=De2+toA(rest(k).norm())*pow(eu,k-n-1);
 Je=Je+De2*pow(eu,n)*(1+eu*(2+log(1+eu+rFirst)));}
 TM v=Y[n];for(int k=n-1;k>=0;k--)v=v*W+Y[k];const TM X0=TM(1)+pe+te*e,q0=e2*inv(X0);TM h3=Z(A(3)/2)*tlog(X0)+hf*tlog(TM(1)+q0*q0);std::vector<TM> Pi(n);Pi[n-1]=Y[n];for(int k=n-1;k>=1;k--)Pi[k-1]=Y[k]-Pi[k]*e;TM Jt;for(int k=n-1;k>=0;k--)Jt=Jt*W+Z(A(1)/(k+1))*Pi[k];Jt=Jt*W;
 A lg;{A g=ab(g1);lg=-3*log(g);}TM lnS=TM(Z(lg))+h3-Jt;
 // near part
 const TD ed=todbl(ep),pd=todbl(p),tdd=todbl(t),bd=todbl(be);const cd ic(0,1);
 auto F=[&](cd LL,const TD&V)->TD{cd z=std::exp(LL);TD a=lin(-z/2.,ed,0.,ed);a[0]+=1.;cd c=1./a[0];TD k{};TD qd=lin(-c,a,0.,a);qd[0]=0;k[0]=1;for(int i=0;i<ND;i++){k=mulD(qd,k);k[0]+=1.;}for(auto&x:k)x*=c;
  TD nn=lin(ic*z,pd,z,ed);for(int i=0;i<TB.n;i++)nn[i]+=ic*tdd[i];nn[0]+=ic*z*z-1.;TD mm=lin(z,bd,-1.5*ic*z,pd);mm[0]-=3.*ic*z*z;TD s=mulD(nn,V);for(int i=0;i<TB.n;i++)s[i]+=mm[i];s=mulD(s,k);TD w=mulD(V,V);for(int i=0;i<TB.n;i++)s[i]=-(w[i]-V[i]+s[i]);return s;};
 TD vc=todbl(v);A rad=up(toA((v-fromTD(vc)).norm()));TM It;A Ie=0;const int NS=nd.size()-1;const TM pze=i1*p+ep,bp=be-i3*hf*p;TD dA=F(nd[0],vc);
 for(int j=0;j<NS;j++){const cd La=nd[j],Lb=nd[j+1],dh0=Lb-La;const Z chi=fromc(La)-fromc(Lb),Lc=(fromc(La)+fromc(Lb))/2;const A ch=up(ab(chi));const int sub=(std::exp(2*La.real())*std::abs(dh0)>1.5)?4:2;const cd dh=dh0/(double)sub;TD x=vc;
  for(int s=0;s<sub;s++){cd LL=La+(double)s*dh;TD k1=s?F(LL,x):dA,k2=F(LL+dh/2.,lin(1,x,dh/2.,k1)),k3=F(LL+dh/2.,lin(1,x,dh/2.,k2)),k4=F(LL+dh,lin(1,x,dh,k3));for(int m=0;m<TB.n;m++)x[m]+=dh/6.*(k1[m]+2.*k2[m]+2.*k3[m]+k4[m]);}
  TD dB=F(Lb,x);const cd hd=La-Lb;TD c0,c1,c2,c3;for(int m=0;m<TB.n;m++){cd V0=x[m],V1=vc[m],G0=dB[m]*hd,G1=dA[m]*hd;c0[m]=(V0+V1)/2.+(G0-G1)/8.;c1[m]=(V1-V0)*1.5-(G0+G1)/4.;c2[m]=(G1-G0)/2.;c3[m]=((V0-V1)*12.+(G0+G1)*6.)/6.;}
  // continuity: the cubic hits x and vc up to rounding, charged below
  TJ V;V.c[0]=fromTD(c0);V.c[1]=fromTD(c1);V.c[2]=fromTD(c2);V.c[3]=fromTD(c3);
  TM end1=V.c[0]+hf*V.c[1]+hf*hf*V.c[2]+hf*hf*hf*V.c[3]-fromTD(vc),end0=V.c[0]-hf*V.c[1]+hf*hf*V.c[2]-hf*hf*hf*V.c[3]-fromTD(x);rad=up(rad+toA(end1.norm()));
  Z zc=exp(Lc),z2=zc*zc;TJ nn,mm,kk;Z zk=zc,z2k=z2;std::vector<Z> zz;for(int k=0;k<KT;k++){if(k){zk=zk*chi/k;z2k=z2k*(2*chi)/k;}zz.push_back(zk);nn.c[k]=zk*pze+TM(I*z2k);mm.c[k]=zk*bp-TM(3*I*z2k);}
  nn.c[0]=nn.c[0]+i1*t-TM(1);if(!(ch<q(1,2)))throw TMerr();A f5=1;for(int k=2;k<=KT;k++)f5=f5*k;A rz=up(ab(zc)*pow(ch/2,KT)/f5*2),rz2=up(ab(z2)*pow(ch,KT)/f5*2);nn.r=mabs(rz)*pze.norm()+mabs(rz2);mm.r=mabs(rz)*bp.norm()+mabs(3*rz2);
  TM k0=inv(TM(1)-(hf*zc)*ep),ek=(hf*ep)*k0;kk.c[0]=k0;for(int k=1;k<KT;k++){TM s;for(int i=1;i<=k;i++)s=s+zz[i]*kk.c[k-i];kk.c[k]=ek*s;}
  {Mg o,ne=(hf*ep).norm();for(int i=1;i<KT;i++)for(int k=0;k<KT;k++)if(i+k>=KT)o=o+mabs(zz[i])*kk.c[k].norm()*half(i+k);Mg nk=njet(kk);o=(o+mabs(rz)*nk)*ne;A R=toA(o);if(!(R<q(1,2)))throw TMerr();kk.r=mabs(up(toA(nk)*R/(1-R)));} // (1-e z/2)k_trunc=1+R
  TJ s=mulJ(nn,V,KT-1,3);for(int k=0;k<KT;k++)s.c[k]=s.c[k]+mm.c[k];s.r=s.r+mm.r;s=mulJ(kk,s);TJ w=mulJ(V,V,3,3);Mg df=(s.r+w.r)*mabs(ch);
  for(int k=0;k<KT;k++){TM d=chi*(w.c[k]-V.c[k]+s.c[k]);if(k<3)d=d+Z(k+1)*V.c[k+1];df=df+d.norm()*half(k);}A def=toA(df);
  A mu0;{TM J0=chi*(Z(2)*V.c[0]+nn.c[0]*kk.c[0]-TM(1));Mg s;for(int i=1;i<TB.n;i++){A x;arb_set(x.a,acb_realref(J0.c+i));s=s+mabs(x);}Mg nk=njet(kk),nnj=njet(nn),dn,dk,dv;for(int k=1;k<KT;k++){dn=dn+nn.c[k].norm()*half(k);dk=dk+kk.c[k].norm()*half(k);dv=dv+V.c[k].norm()*half(k);}dn=dn+nn.r;dk=dk+kk.r;s=s+J0.e+mabs(ch)*(Mg(2.)*dv+dn*nk+nn.c[0].norm()*dk);mu0=up(J0.c0().re()+toA(s));}
  A Eb=up(rad*q(11,10)+def+pow(A(10),-12)),nr;bool good=false;for(int it=0;it<14;it++){A mu=up(mu0+ch*Eb),ex=exp(mu);A gg=ab(mu)<q(1,1000)?A(exp(ab(mu))):A((ex-1)/mu);nr=up(ex*rad+def*up(gg));A mx=up(hi(rad,nr)+def);if(mx<Eb){good=true;break;}Eb=up(mx*q(21,20)+pow(A(10),-13));}
  if(!good||!(Eb<20)){o.why="radius";return o;}
  It=It+chi*(V.c[0]+Z(A(1)/12)*V.c[2]);Ie=up(Ie+ch*Eb);rad=up(nr+toA(end0.norm()));vc=x;dA=dB;double rr=dbl(rad);if(rr>o.rad)o.rad=rr;}
 A r0=exp(fromd(nd[NS].real())),V=up(toA(fromTD(vc).norm())+rad),pb=toA(p.norm()),eb=toA(ep.norm()),tb=toA(t.norm()),ku=up((toA(be.norm())+3*(r0+pb/2))*q(101,100));if(!(V+ku*r0*3+2*r0*(pb+r0+2*eb+eb*tb)<q(1,2))){o.why="end";return o;}
 A eX=up(2*(Je+Ie+V/q(3,2)+2*ku*r0));TM X=Z(2)*(lnS-It);for(int i=0;i<TB.n;i++)arb_zero(acb_imagref(X.c+i));X.e=X.e+mabs(eX);
 TM S2=texp(X)*inv(TM(1)+t*t),th;
 if(tm<.66){TM t2=t*t,s;const int KK=44;for(int k=KK;k>=1;k--){A z;arb_zeta_ui(z.a,2*k,prec);s=t2*(TM(Z((k%2?1:-1)*z))+Z(1)*s);}A tt=fromd(tm);s.e=s.e+mabs(up(2*pow(tt,2*KK+2)/(1-tt*tt)));th=hf*t+Z(1/(2*pi()))*(TM(1)+Z(2)*s);}
 else th=t*inv(TM(1)-texp(Z(-2*pi())*t));
 TM Df=S2-th;A c=Df.c0().re();Mg s=Df.e;for(int i=1;i<TB.n;i++){A x;arb_set(x.a,acb_realref(Df.c+i));s=s+mabs(x);}
 o.low=low(c-toA(s));o.Dc=dbl(c);o.sumc=md(Df.e);o.ok=arb_is_finite(o.low.a);return o;}
inline DO dtm(const double*L,const double*H,int n,double rw,double psi,double phin,double step=.025,double rend=.0004){TM v[4];for(int k=0;k<4;k++)v[k]=var((fromd(L[k])+fromd(H[k]))/2,(fromd(H[k])-fromd(L[k]))/2,k);return dtmP(v[0],v[1],v[2],v[3],n,rw,psi,phin,step,rend);}
inline TM tsqrt(const TM&x){Z c=x.c0(),i=1/c,r;acb_sqrt(r.a,c.a,prec);TM q=nil(i*x);Mg m=q.norm();if(!small1(m))throw TMerr();A co=1;TM s(1),pw(1);for(int k=1;k<=ND;k++){co=co*(3-2*k)/(2*k);pw=pw*q;s=s+Z(co)*pw;}s.e=s.e+geo(m,ND+1);return r*s;} // |binom(1/2,k)|<=1
