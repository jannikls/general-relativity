// Exact linear Einstein-Maxwell perturbations of Kerr-Newman (M=1), Chandrasekhar first-order system (Mark et al. 1409.5800 eqs j1-j4),
// regular (ingoing) tetrad variables A=Delta^2 psi_2, Kp=Delta^2 k, B=Delta psi_1, S=Delta s, e^{-i int K/Delta} stripped.
// T = truncated power series in a (order a^2) or plain complex at finite a.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
#include <cstring>
#ifdef DBL
typedef double R;
#else
typedef long double R;
#endif
typedef std::complex<R> C; const C I(0,1); const R PI=std::acos((R)-1); 
struct Jet{C c[3];Jet(){c[0]=c[1]=c[2]=0;}Jet(C x){c[0]=x;c[1]=c[2]=0;}Jet(R x){c[0]=x;c[1]=c[2]=0;}};
inline Jet operator+(Jet a,const Jet&b){for(int i=0;i<3;i++)a.c[i]+=b.c[i];return a;} inline Jet operator-(Jet a,const Jet&b){for(int i=0;i<3;i++)a.c[i]-=b.c[i];return a;} inline Jet operator-(Jet a){for(int i=0;i<3;i++)a.c[i]=-a.c[i];return a;}
inline Jet operator*(const Jet&a,const Jet&b){Jet r;r.c[0]=a.c[0]*b.c[0];r.c[1]=a.c[0]*b.c[1]+a.c[1]*b.c[0];r.c[2]=a.c[0]*b.c[2]+a.c[1]*b.c[1]+a.c[2]*b.c[0];return r;}
inline Jet operator*(const Jet&a,R b){Jet r=a;for(int i=0;i<3;i++)r.c[i]*=b;return r;}
inline Jet inv(const Jet&b){Jet r;C i=(R)1/b.c[0];r.c[0]=i;r.c[1]=-b.c[1]*i*i;r.c[2]=(-b.c[2]+b.c[1]*b.c[1]*i)*i*i;return r;}
inline C inv(const C&b){return (R)1/b;}
inline Jet cj(const Jet&a){Jet r;for(int i=0;i<3;i++)r.c[i]=std::conj(a.c[i]);return r;} inline C cj(const C&a){return std::conj(a);}
inline R lead(const Jet&a){return std::abs(a.c[0]);} inline R lead(const C&a){return std::abs(a);}
inline R sz(const Jet&a){return std::abs(a.c[0])+std::abs(a.c[1])+std::abs(a.c[2]);} inline R sz(const C&a){return std::abs(a);}
inline Jet Texp(const Jet&a){C e=std::exp(a.c[0]);Jet r;r.c[0]=e;r.c[1]=e*a.c[1];r.c[2]=e*(a.c[2]+(R)0.5*a.c[1]*a.c[1]);return r;} inline C Texp(const C&a){return std::exp(a);}
inline Jet Tsqrt(const Jet&a){Jet r;C s=std::sqrt(a.c[0]);r.c[0]=s;r.c[1]=a.c[1]/((R)2*s);r.c[2]=(a.c[2]-r.c[1]*r.c[1])/((R)2*s);return r;} inline C Tsqrt(const C&a){return std::sqrt(a);}
template<class T>T avar(R a);template<>Jet avar<Jet>(R){Jet r;r.c[1]=1;return r;}template<>C avar<C>(R a){return C(a);}
template<class T>struct Mat{int n,m;std::vector<T>v;Mat(int n_=0,int m_=0):n(n_),m(m_),v(n_*m_){}T&operator()(int i,int j){return v[i*m+j];}const T&operator()(int i,int j)const{return v[i*m+j];}};
typedef std::vector<R> RM;
static void jac(int N,RM A,RM&ev,RM&V){V.assign(N*N,0);for(int i=0;i<N;i++)V[i*N+i]=1;for(int sw=0;sw<80;sw++){R off=0;for(int i=0;i<N;i++)for(int j=0;j<i;j++)off+=A[i*N+j]*A[i*N+j];if(off<(sizeof(R)>8?1e-38L:1e-32L))break;for(int p=0;p<N;p++)for(int q=p+1;q<N;q++){R g=A[p*N+q];if(g==0)continue;R th=(A[q*N+q]-A[p*N+p])/(2*g);R t=(th>=0?1:-1)/(std::fabs(th)+std::sqrt(th*th+1));R c=1/std::sqrt(t*t+1),s=t*c;for(int k=0;k<N;k++){R x=A[k*N+p],y=A[k*N+q];A[k*N+p]=c*x-s*y;A[k*N+q]=s*x+c*y;}for(int k=0;k<N;k++){R x=A[p*N+k],y=A[q*N+k];A[p*N+k]=c*x-s*y;A[q*N+k]=s*x+c*y;}for(int k=0;k<N;k++){R x=V[k*N+p],y=V[k*N+q];V[k*N+p]=c*x-s*y;V[k*N+q]=s*x+c*y;}}}ev.resize(N);for(int i=0;i<N;i++)ev[i]=A[i*N+i];}
template<class T>struct Sys{int n1,n2,m;R Q;T a,w,d,rp,rm,Ap,Am,cc;std::vector<int>L1,L2;RM x1,x2,U1,U2,La,S12;int NT;R lam;
  Sys(R aval,R Q_,int m_,R w_,int lo,int hi,int NT_=0):m(m_),Q(Q_){NT=NT_?NT_:(sizeof(R)>8?52:42);a=avar<T>(aval);w=T(C(w_));T c=a*a+T(C(Q*Q));cc=c;d=Tsqrt(T(C(1))-c);rp=T(C(1))+d;rm=c*inv(rp);Ap=rp*rp+a*a;Am=rm*rm+a*a;
    int am=std::abs(m);for(int l=std::max(lo,std::max(1,am));l<=hi;l++)L1.push_back(l);for(int l=std::max(lo,std::max(2,am));l<=hi;l++)L2.push_back(l);n1=L1.size();n2=L2.size();
    auto X=[&](std::vector<int>&L,int s,RM&M){int n=L.size();M.assign(n*n,0);for(int i=0;i<n;i++){R l=L[i];M[i*n+i]=-(R)m*s/(l*(l+1));if(i+1<n){R k=l+1;M[i*n+i+1]=M[(i+1)*n+i]=std::sqrt((k*k-m*m)*(k*k-s*s)/(4*k*k-1))/k;}}};
    RM X1,X2;X(L1,1,X1);X(L2,2,X2);jac(n1,X1,x1,U1);jac(n2,X2,x2,U2);RM l12(n1*n2,0),s12(n1*n2,0);auto lm=[&](int l){return std::sqrt((R)(l-1)*(l+2));};
    for(int i=0;i<n1;i++)for(int j=0;j<n2;j++){if(L1[i]==L2[j])l12[i*n2+j]=lm(L1[i]);// S12=-(Lam X2 - X1 Lam)
      R t=0;for(int k=0;k<n2;k++)if(L2[k]==L1[i])t+=lm(L1[i])*X2[k*n2+j];for(int k=0;k<n1;k++)if(L1[k]==L2[j])t-=X1[i*n1+k]*lm(L2[j]);s12[i*n2+j]=-t;}
    auto tr=[&](RM&M){RM t(n1*n2,0),o(n1*n2,0);for(int i=0;i<n1;i++)for(int j=0;j<n2;j++)for(int k=0;k<n1;k++)t[i*n2+j]+=U1[k*n1+i]*M[k*n2+j];for(int i=0;i<n1;i++)for(int j=0;j<n2;j++)for(int k=0;k<n2;k++)o[i*n2+j]+=t[i*n2+k]*U2[k*n2+j];return o;};
    La=tr(l12);S12=tr(s12);lam=lm(hi)+2;}
  typedef Mat<T> M;
  // out(n1) += coef*Mx*in(n2) or transposed
  void m12(const RM&K,const T&c,const M&in,M&o)const{for(int i=0;i<n1;i++)for(int j=0;j<n2;j++){T f=c*K[i*n2+j];for(int k=0;k<in.m;k++)o(i,k)=o(i,k)+f*in(j,k);}}
  void m21(const RM&K,const T&c,const M&in,M&o)const{for(int j=0;j<n2;j++)for(int i=0;i<n1;i++){T f=c*K[i*n2+j];for(int k=0;k<in.m;k++)o(j,k)=o(j,k)+f*in(i,k);}}
  void lowerBlock(const RM&K,R s,const M&in,M&o)const{const int nc=in.m;for(int i=0;i<n1;i++)for(int j=0;j<n2;j++){R f=s*K[i*n2+j];if(f==0)continue;const R*x=(const R*)&in.v[j*nc];R*y=(R*)&o.v[i*nc];const int L=nc*(int)(sizeof(T)/sizeof(R));for(int k=0;k<L;k++)y[k]+=f*x[k];}}
  void r21(const RM&K,R s,const M&in,M&o)const{const int nc=in.m;for(int j=0;j<n2;j++)for(int i=0;i<n1;i++){R f=s*K[i*n2+j];if(f==0)continue;const R*x=(const R*)&in.v[i*nc];R*y=(R*)&o.v[j*nc];const int L=nc*(int)(sizeof(T)/sizeof(R));for(int k=0;k<L;k++)y[k]+=f*x[k];}}
  static M comb(const T&u,const M&A,const T&v,const M&B){M o(A.n,A.m);for(size_t i=0;i<o.v.size();i++)o.v[i]=u*A.v[i]+v*B.v[i];return o;}
  // series about r0. type 0 ordinary (all four given), 1 regular at horizon (A,Kp given), 2 singular at horizon (B,S given)
  void run(M&A0,M&K0,M&B0,M&S0,T r0,T h,int type)const{int nc=std::max(A0.m,B0.m);T one=T(C(1)),tI=T(I);T D0=type?T(C(0)):(r0-rp)*(r0-rm),D1=r0*(R)2-T(C(2));T g0=tI*(w*(r0*r0+a*a)-a*(R)m)*(R)2+D1,g1=tI*w*r0*(R)4+T(C(2)),g2=tI*w*(R)2;T rho=type==2?g0*inv(D1):T(C(0));
    std::vector<T>P1(n1),P2(n2),Rone(n1),R2(n2);for(int i=0;i<n1;i++){P1[i]=inv(r0-tI*a*x1[i]);Rone[i]=inv(r0+tI*a*x1[i]);}for(int i=0;i<n2;i++){P2[i]=inv(r0-tI*a*x2[i]);R2[i]=inv(r0+tI*a*x2[i]);}
    T iD0=type?T(C(0)):inv(D0);T aw=a*w,c3=tI*a*(R)3;R q2=Q*Q;
    struct Tr{M p,c;};M A=A0,Kp=K0,B=B0,S=S0;if(type==1){B=M(n1,nc);S=M(n2,nc);}if(type==2){A=M(n2,nc);Kp=M(n1,nc);}
    M z1(n1,nc),z2(n2,nc);// previous-order helper values
    M PA=z2,PPA=z2,PK=z1,PB=z1,PPB=z1,PS=z2,RK=z1,RRK=z1,RS=z2,RRS=z2,Bm=z1,Bmm=z1,Sm=z2,Smm=z2,PBm=z1,PBmm=z1,PSm=z2,PSmm=z2;
    M sA=z2,sK=z1,sB=z1,sS=z2;T hp=one;
    auto geo=[&](M&U,const M&f,const std::vector<T>&P){for(int i=0;i<f.n;i++)for(int k=0;k<nc;k++)U(i,k)=(f(i,k)-U(i,k))*P[i];};
    for(int n=0;n<=NT;n++){
      // helpers with order n of A,Kp
      M PPAm=PPA,RRKm=RRK;geo(PA,A,P2);geo(PPA,PA,P2);geo(PK,Kp,P1);geo(RK,Kp,Rone);geo(RRK,RK,Rone);
      M rb(n1,nc),rs(n2,nc);lowerBlock(La,1,A,rb);lowerBlock(S12,-1,comb(aw,A,c3,PA),rb);r21(La,-1,Kp,rs);r21(S12,1,comb(aw,Kp,c3,PK),rs);
      for(int i=0;i<n1;i++)for(int k=0;k<nc;k++){T rr=r0*RRK(i,k)+RRKm(i,k);rb(i,k)=rb(i,k)+Kp(i,k)*(R)6-RK(i,k)*(8*q2)+rr*(4*q2);}
      for(int i=0;i<n2;i++)for(int k=0;k<nc;k++){T F=(r0*PPA(i,k)+PPAm(i,k))*(R)2-PA(i,k);rs(i,k)=rs(i,k)+F;}
      if(type==1||(type==2&&n>0)){T den=inv(D1*(T(C(n))+rho)-g0);for(int i=0;i<n1;i++)for(int k=0;k<nc;k++)B(i,k)=(rb(i,k)+g1*Bm(i,k)+g2*Bmm(i,k)-(D1*PBm(i,k)+PBmm(i,k))*(R)3-(T(C(n-1))+rho)*Bm(i,k))*den;
        for(int i=0;i<n2;i++)for(int k=0;k<nc;k++)S(i,k)=(rs(i,k)+g1*Sm(i,k)+g2*Smm(i,k)-(D1*PSm(i,k)+PSmm(i,k))*(R)3-(T(C(n-1))+rho)*Sm(i,k))*den;}
      M PPBm=PPB,RRSm=RRS;geo(PB,B,P1);geo(PPB,PB,P1);geo(PS,S,P2);geo(RS,S,R2);geo(RRS,RS,R2);
      for(size_t i=0;i<sA.v.size();i++){sA.v[i]=sA.v[i]+A.v[i]*hp;sS.v[i]=sS.v[i]+S.v[i]*hp;}for(size_t i=0;i<sB.v.size();i++){sK.v[i]=sK.v[i]+Kp.v[i]*hp;sB.v[i]=sB.v[i]+B.v[i]*hp;}
      if(n==NT)break;
      M An(n2,nc),Kn(n1,nc),Bn,Sn;r21(La,1,B,An);r21(S12,-1,comb(aw,B,c3,PB),An);lowerBlock(La,-1,S,Kn);lowerBlock(S12,1,comb(aw,S,c3,PS),Kn);T in1=inv(T(C(n+1))+rho);
      for(int i=0;i<n2;i++)for(int k=0;k<nc;k++){T rr=r0*RRS(i,k)+RRSm(i,k);An(i,k)=(An(i,k)+PA(i,k)*(R)3+S(i,k)*(R)6-RS(i,k)*(4*q2)-rr*(4*q2))*in1;}
      for(int i=0;i<n1;i++)for(int k=0;k<nc;k++){T F=(r0*PPB(i,k)+PPBm(i,k))*(R)2-PB(i,k);Kn(i,k)=(Kn(i,k)+PK(i,k)*(R)3+F*(R)2)*in1;}
      if(type==0){Bn=M(n1,nc);Sn=M(n2,nc);T f=iD0*((R)1/(n+1));for(int i=0;i<n1;i++)for(int k=0;k<nc;k++)Bn(i,k)=(rb(i,k)+g0*B(i,k)+g1*Bm(i,k)+g2*Bmm(i,k)-(D0*PB(i,k)+D1*PBm(i,k)+PBmm(i,k))*(R)3-D1*B(i,k)*(R)n-Bm(i,k)*(R)(n-1))*f;
        for(int i=0;i<n2;i++)for(int k=0;k<nc;k++)Sn(i,k)=(rs(i,k)+g0*S(i,k)+g1*Sm(i,k)+g2*Smm(i,k)-(D0*PS(i,k)+D1*PSm(i,k)+PSmm(i,k))*(R)3-D1*S(i,k)*(R)n-Sm(i,k)*(R)(n-1))*f;}
      Bmm=Bm;Bm=B;Smm=Sm;Sm=S;PBmm=PBm;PBm=PB;PSmm=PSm;PSm=PS;A=An;Kp=Kn;if(type==0){B=Bn;S=Sn;}hp=hp*h;}
    A0=sA;K0=sK;B0=sB;S0=sS;}
  C v0(const Jet&x)const{return x.c[0];} C v0(const C&x)const{return x;}
  R rate(C r)const{C w0=v0(w),a0=v0(a);R D=std::abs((r-v0(rp))*(r-v0(rm)));return 2*std::abs(w0*(r*r+a0*a0)-a0*(R)m)/D+lam/std::sqrt(D)+4/std::abs(r)+0*D;}
  R cd(C r)const{R a0=std::abs(v0(a));R y=std::fabs(r.imag());R e=y>a0?y-a0:0;return std::hypot(r.real(),e);}
  // slow (ingoing) formal series at infinity; returns top block (A,Kp)(r) as function of leading (A0,K0)
  void inf(T r,M&TA,M&TK)const{int nc=n1+n2;int N=60;std::vector<M>A(N+1),K(N+1),B(N+1),S(N+1);A[0]=M(n2,nc);K[0]=M(n1,nc);for(int i=0;i<n2;i++)A[0](i,i)=T(C(1));for(int i=0;i<n1;i++)K[0](i,n2+i)=T(C(1));T tI=T(I),ia=tI*a,one=T(C(1)),aw=a*w,c3=ia*(R)3;T iw=inv(tI*w*(R)2);T k0=w*a*a-a*(R)m;R q2=Q*Q;int J=std::is_same<T,Jet>::value?2:60;
    auto pw=[&](const std::vector<M>&F,int n,const RM&x,int sgn,auto cf,int j0){// sum_{j>=j0} cf(j)(sgn i a x)^j F[n-j]
      M o(F[0].n,nc);for(int i=0;i<o.n;i++){T p=one;T b=ia*(sgn*x[i]);for(int j=0;j<=std::min(J,n);j++){if(j>=j0){R c=cf(j);for(int k=0;k<nc;k++)o(i,k)=o(i,k)+p*F[n-j](i,k)*c;}p=p*b;}}return o;};
    auto un=[](int){return (R)1;};auto f2=[](int j){return (R)(2*j+1);};
    auto add=[&](M&o,const M&x,R c){for(size_t i=0;i<o.v.size();i++)o.v[i]=o.v[i]+x.v[i]*c;};
    T ri=inv(r),p=one;TA=A[0];TK=K[0];R last=1e30;
    for(int n=0;n<=N;n++){if(n>0){A[n]=M(n2,nc);K[n]=M(n1,nc);add(A[n],pw(A,n,x2,1,un,1),3);add(K[n],pw(K,n,x1,1,un,1),3);
        m21(La,one,B[n-1],A[n]);m21(S12,-aw,B[n-1],A[n]);add(A[n],S[n-1],6);m12(La,-one,S[n-1],K[n]);m12(S12,aw,S[n-1],K[n]);
        if(n>1){m21(S12,-c3,pw(B,n-2,x1,1,un,0),A[n]);add(A[n],pw(S,n-2,x2,-1,[&](int j){return (R)(-4-2*j);},0),2*q2);m12(S12,c3,pw(S,n-2,x2,1,un,0),K[n]);add(K[n],pw(B,n-2,x1,1,f2,0),2);}
        for(auto&z:A[n].v)z=z*(-(R)1/n);for(auto&z:K[n].v)z=z*(-(R)1/n);}
      M b(n1,nc),s(n2,nc);m12(La,-one,A[n],b);m12(S12,aw,A[n],b);add(b,K[n],-6);m21(La,one,K[n],s);m21(S12,-aw,K[n],s);
      if(n>0){m12(S12,c3,pw(A,n-1,x2,1,un,0),b);add(b,pw(K,n-1,x1,-1,[&](int j){return (R)(2*j-2);},0),-2*q2);m21(S12,-c3,pw(K,n-1,x1,1,un,0),s);add(s,pw(A,n-1,x2,1,f2,0),-1);}
      auto rest=[&](M&o,const std::vector<M>&F,const RM&x){for(int q=1;q<=3;q++){int n1_=n-q;if(n1_<0)break;T cf=q==1?T(C((R)(1-n1_)-2)):q==2?T(C(-2*(R)(1-n1_)+2))-tI*k0*(R)2:cc*(R)(1-n1_);for(size_t i=0;i<o.v.size();i++)o.v[i]=o.v[i]+cf*F[n1_].v[i];M t=pw(F,n1_,x,1,un,0);T c2=q==1?T(C(3)):q==2?T(C(-6)):cc*(R)3;for(size_t i=0;i<o.v.size();i++)o.v[i]=o.v[i]+c2*t.v[i];}};
      rest(b,B,x1);rest(s,S,x2);for(auto&z:b.v)z=z*iw;for(auto&z:s.v)z=z*iw;B[n]=b;S[n]=s;
      if(n>0){p=p*ri;R mx=0,tot=0;for(size_t i=0;i<TA.v.size();i++){T t=A[n].v[i]*p;mx=std::max(mx,sz(t));TA.v[i]=TA.v[i]+t;}for(size_t i=0;i<TK.v.size();i++){T t=K[n].v[i]*p;mx=std::max(mx,sz(t));TK.v[i]=TK.v[i]+t;}(void)tot;if(mx<1e-19)break;if(n>45&&mx>last)break;last=mx;}}
    T r3=r*r*r;for(auto&z:TA.v)z=z*r3;for(auto&z:TK.v)z=z*r3;}
  static M solve(M A,M B){int n=A.n;for(int i=0;i<n;i++){R mx=0;for(int k=0;k<n;k++)mx=std::max(mx,lead(A(i,k)));if(mx>0){R s=(R)1/mx;for(int k=0;k<n;k++)A(i,k)=A(i,k)*s;for(int k=0;k<B.m;k++)B(i,k)=B(i,k)*s;}}for(int c=0;c<n;c++){int p=c;for(int i=c+1;i<n;i++)if(lead(A(i,c))>lead(A(p,c)))p=i;if(p!=c){for(int k=0;k<n;k++)std::swap(A(p,k),A(c,k));for(int k=0;k<B.m;k++)std::swap(B(p,k),B(c,k));}T iv=inv(A(c,c));for(int i=0;i<n;i++)if(i!=c){T f=A(i,c)*iv;if(sz(f)==0)continue;for(int k=c;k<n;k++)A(i,k)=A(i,k)-f*A(c,k);for(int k=0;k<B.m;k++)B(i,k)=B(i,k)-f*B(c,k);}for(int k=c;k<n;k++)A(c,k)=A(c,k)*iv;for(int k=0;k<B.m;k++)B(c,k)=B(c,k)*iv;}return B;}
  R hst()const{return 0;}
  // horizon map to r_-  (Dm: 2n x 2n regular coefficients) and to infinity (Jm)
  void maps(M&Dm,M&Jm)const{int nc=n1+n2;C d0=v0(d),rp0=v0(rp),rm0=v0(rm);R dd=d0.real();
    auto startl=[&](M&A,M&K,M&B,M&S){A=M(n2,nc);K=M(n1,nc);B=M(n1,nc);S=M(n2,nc);for(int i=0;i<n2;i++)for(int j=0;j<n2;j++)A(j,i)=T(C(U2[i*n2+j]));for(int i=0;i<n1;i++)for(int j=0;j<n1;j++)K(j,n2+i)=T(C(U1[i*n1+j]));};
    auto start=[&](M&A,M&K,M&B,M&S){A=M(n2,nc);K=M(n1,nc);B=M(n1,nc);S=M(n2,nc);for(int i=0;i<n2;i++)A(i,i)=T(C(1));for(int i=0;i<n1;i++)K(i,n2+i)=T(C(1));};
    auto hs=[&](R r0,R lim){R h=lim;R w0=std::abs(v0(w));while(h*(4*w0*r0+lam*lam+4)/(2*dd)>10)h*=0.7;return h;};
    {M A,K,B,S;startl(A,K,B,S);R h=hs(rp0.real(),0.38*std::min(2*dd,cd(rp0)));T hh=d*(-h/dd);run(A,K,B,S,rp,hh,1);R z=1-h/dd;R hm=hs(rm0.real(),0.38*std::min(2*dd,cd(rm0)));R ze=-1+hm/dd;
      while(z>ze){C r=C(1)+d0*z;R st=std::min({(R)0.5*dd*std::min(1-z,1+z),(R)0.5*cd(r),(R)9/rate(r)})/dd;if(z-st<ze)st=z-ze;T r0=T(C(1))+d*z;run(A,K,B,S,r0,d*(-st),0);z-=st;}
      M Ar,Kr,Br,Sr;start(Ar,Kr,Br,Sr);T hq=d*(hm/dd);run(Ar,Kr,Br,Sr,rm,hq,1);M As(n2,nc),Ks(n1,nc),Bs(n1,nc),Ss(n2,nc);for(int i=0;i<n2;i++)Ss(i,i)=T(C(1));for(int i=0;i<n1;i++)Bs(i,n2+i)=T(C(1));run(As,Ks,Bs,Ss,rm,hq,2);
      M F(2*nc,2*nc),G(2*nc,nc);for(int k=0;k<nc;k++){auto put=[&](M&X,int c,M&a_,M&k_,M&b_,M&s_){for(int i=0;i<n2;i++)X(i,c)=a_(i,k);for(int i=0;i<n1;i++)X(n2+i,c)=k_(i,k);for(int i=0;i<n1;i++)X(nc+i,c)=b_(i,k);for(int i=0;i<n2;i++)X(nc+n1+i,c)=s_(i,k);};put(F,k,Ar,Kr,Br,Sr);put(F,nc+k,As,Ks,Bs,Ss);put(G,k,A,K,B,S);}
      M X=solve(F,G);Dm=M(nc,nc);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++)Dm(i,k)=X(i,k);}
    {M A,K,B,S;startl(A,K,B,S);R h=hs(rp0.real(),0.38*std::min(2*dd,cd(rp0)));run(A,K,B,S,rp,T(I*h),1);R y=h;R w0=std::abs(v0(w));R Y=std::max((R)22,(lam*lam+4*std::abs(v0(a)*(R)m))/4)/w0;
      while(y<Y){C r=rp0+I*y;R st=std::min((R)0.5*y,(R)9/rate(r));if(y+st>Y)st=Y-y;T r0=rp+T(I*y);run(A,K,B,S,r0,T(I*st),0);y+=st;}
      M TA,TK;T r0=rp+T(I*Y);inf(r0,TA,TK);M F(nc,nc),G(nc,nc);for(int k=0;k<nc;k++){for(int i=0;i<n2;i++){F(i,k)=TA(i,k);G(i,k)=A(i,k);}for(int i=0;i<n1;i++){F(n2+i,k)=TK(i,k);G(n2+i,k)=K(i,k);}}Jm=solve(F,G);}
  }
  // forms and flux: returns trace restricted to l-block (lsel<0: all). also gam: sum of Gamma, and uni: (p/q)D P^-1 trace
  void flux(T&E,T&Gam,T&BB,int lsel,int lcut=0)const{int nc=n1+n2;M Dm,Jm;maps(Dm,Jm);T q=w-a*inv(Ap)*(R)m,p=w-a*inv(Am)*(R)m;T Kp_=Ap*q,Km=Am*p;T D2=d*d*(R)4;T fp=inv(Ap*(D2+Kp_*Kp_*(R)4)*q*q),fm=inv(Am*(D2+Km*Km*(R)4)*p*p),fi=inv(w*w*w*w)*(R)0.25;
    auto wt=[&](int i){return i<n2?(R)0.25:Q*Q;};M D(nc,nc),J(nc,nc);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++){T s,t;for(int j=0;j<nc;j++){s=s+cj(Dm(j,i))*Dm(j,k)*wt(j);t=t+cj(Jm(j,i))*Jm(j,k)*wt(j);}D(i,k)=s*fm;J(i,k)=t*fi;}
    // J^{-1} via Jm: J^{-1}=Jm^{-1} (wt fi)^{-1} Jm^{-dagger}
    M Id(nc,nc);for(int i=0;i<nc;i++)Id(i,i)=T(C(1));M Ji=solve(Jm,Id);M JI(nc,nc);T ifi=inv(fi);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++){T s;for(int j=0;j<nc;j++)s=s+Ji(i,j)*cj(Ji(k,j))*((R)1/wt(j));JI(i,k)=s*ifi;}
    T x=p*Am*inv(d)*(2*PI);T n;{T e=Texp(-x);n=e*inv(T(C(1))-e);}T iq=inv(q);T one=T(C(1));
    M X(nc,nc),Y(nc,nc);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++){T s;for(int j=0;j<nc;j++){T v=D(j,k)*p*iq;s=s+JI(i,j)*v;}X(i,k)=s-JI(i,k)*fp*wt(k)*(one+n);Y(i,k)=JI(i,k)*fp*wt(k);}
    // rotate to l basis
    T pre=inv(w)*p*q;E=T();Gam=T();BB=T();auto acc=[&](const M&Z,T&o){int ns[2]={n2,n1};const std::vector<int>*L[2]={&L2,&L1};int off=0;for(int b=0;b<2;b++){int nn=ns[b];for(int l=0;l<nn;l++){if(lsel>=0&&(*L[b])[l]!=lsel)continue;if(lcut>0&&(*L[b])[l]>lcut)continue;o=o+Z(off+l,off+l);}off+=nn;}};
    T e1,g1,b1;acc(X,e1);acc(Y,g1);M PD(nc,nc);T ifp=inv(fp);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++)PD(i,k)=D(i,k)*ifp*((R)1/wt(i))*p*iq;acc(PD,b1);E=e1*pre;Gam=g1*q*inv(w);BB=b1;}
};
static void gl(int n,std::vector<R>&x,std::vector<R>&w){x.resize(n);w.resize(n);for(int i=0;i<n;i++){R z=std::cos(PI*(i+(R)0.75)/(n+(R)0.5)),pp=1;for(int k=0;k<100;k++){R a=1,b=0;for(int j=0;j<n;j++){R c=b;b=a;a=((2*j+1)*z*b-j*c)/(j+1);}pp=n*(z*a-b)/(z*z-1);R dz=a/pp;z-=dz;if(std::fabs(dz)<1e-17)break;}x[i]=z;w[i]=2/((1-z*z)*pp*pp);}}
static void pj(const char*s,const Jet&j){printf("%s %.12Le %.3Le | %.12Le %.3Le | %.12Le %.3Le\n",s,(long double)j.c[0].real(),(long double)j.c[0].imag(),(long double)j.c[1].real(),(long double)j.c[1].imag(),(long double)j.c[2].real(),(long double)j.c[2].imag());}
static void pj(const char*s,const C&j){printf("%s %.14Le %.3Le\n",s,(long double)j.real(),(long double)j.imag());}
int main(int c,char**v){
  if(c<2)return 2;
  std::string cmd=v[1];
  int need=cmd=="mode"||cmd=="sum"?6:cmd=="fmode"?7:
           cmd=="full"||cmd=="mono"||cmd=="fmono"?8:0;
  if(!need||c<need)return 2;
  if(cmd=="mode"){R Q=atof(v[2]);int l=atoi(v[3]),m=atoi(v[4]);R w=atof(v[5]);Sys<Jet>S(0,Q,m,w,l-1,l+1);Jet E,G,B;S.flux(E,G,B,l);pj("E",E);pj("Gam",G);pj("pqBB",B);}
  if(cmd=="fmode"){R a=atof(v[2]),Q=atof(v[3]);int m=atoi(v[4]);R w=atof(v[5]);int hi=atoi(v[6]);Sys<C>S(a,Q,m,w,1,hi);C E,G,B;S.flux(E,G,B,-1,c>7?std::max(std::abs(m),hi-atoi(v[7])):999);pj("E",E);pj("Gam",G);pj("pqBB",B);printf("channels %d\n",S.n1+S.n2);}
  if(cmd=="mono"){R Q=atof(v[2]);int l=atoi(v[3]),m=atoi(v[4]);R w=atof(v[5]);int ex=atoi(v[6]);R fx=atof(v[7]);Sys<Jet>S(0,Q,m,w,l-ex,l+ex);int nc=S.n1+S.n2;typedef Mat<Jet>M;R x=S.rm.c[0].real()*fx;M A(S.n2,2*nc),K(S.n1,2*nc),B(S.n1,2*nc),Z(S.n2,2*nc);int c0=0;for(int i=0;i<S.n2;i++)A(i,c0++)=Jet(C(1));for(int i=0;i<S.n1;i++)K(i,c0++)=Jet(C(1));for(int i=0;i<S.n1;i++)B(i,c0++)=Jet(C(1));for(int i=0;i<S.n2;i++)Z(i,c0++)=Jet(C(1));
    int N=36;for(int k=0;k<N;k++){C r0=std::polar(x,2*PI*k/N),rnext=std::polar(x,2*PI*(k+1)/N);S.run(A,K,B,Z,Jet(r0),Jet(rnext-r0),0);}
    // rotate rows and columns to the l basis, print 4x4 block l<-l of (M-1) at each order
    int sz_[4]={S.n2,S.n1,S.n1,S.n2};const RM*U[4]={&S.U2,&S.U1,&S.U1,&S.U2};const std::vector<int>*L[4]={&S.L2,&S.L1,&S.L1,&S.L2};M*W[4]={&A,&K,&B,&Z};R of[3]={0,0,0};
    for(int j=0;j<3;j++){printf("order a^%d block l=%d (rows/cols A,k,B,s)\n",j,l);for(int b=0;b<4;b++){for(int d=0;d<4;d++){int oc=0;for(int q=0;q<d;q++)oc+=sz_[q];C t=0;int ib=-1,id=-1;for(int i=0;i<sz_[b];i++)if((*L[b])[i]==l)ib=i;for(int i=0;i<sz_[d];i++)if((*L[d])[i]==l)id=i;if(ib<0||id<0)continue;for(int i=0;i<sz_[b];i++)for(int k=0;k<sz_[d];k++)t+=(*W[b])(i,oc+k).c[j]*(*U[b])[ib*sz_[b]+i]*(*U[d])[id*sz_[d]+k];if(j==0&&b==d)t-=1;printf(" (%.2Le,%.2Le)",(long double)t.real(),(long double)t.imag());}printf("\n");}}}
  if(cmd=="fmono"){R a=atof(v[2]),Q=atof(v[3]);int m=atoi(v[4]);R w=atof(v[5]);int hi=atoi(v[6]);R x=atof(v[7]);Sys<C>S(a,Q,m,w,1,hi);typedef Mat<C>M;int nc=S.n1+S.n2;M A(S.n2,2*nc),K(S.n1,2*nc),B(S.n1,2*nc),Z(S.n2,2*nc);int c0=0;for(int i=0;i<S.n2;i++)for(int j=0;j<S.n2;j++)A(j,c0+i)=S.U2[i*S.n2+j];c0+=S.n2;for(int i=0;i<S.n1;i++)for(int j=0;j<S.n1;j++)K(j,c0+i)=S.U1[i*S.n1+j];c0+=S.n1;for(int i=0;i<S.n1;i++)for(int j=0;j<S.n1;j++)B(j,c0+i)=S.U1[i*S.n1+j];c0+=S.n1;for(int i=0;i<S.n2;i++)for(int j=0;j<S.n2;j++)Z(j,c0+i)=S.U2[i*S.n2+j];
    int N=60;for(int k=0;k<N;k++){C r0=std::polar(x,2*PI*k/N),rnext=std::polar(x,2*PI*(k+1)/N);S.run(A,K,B,Z,r0,rnext-r0,0);}
    int cols[4]={0,S.n2,S.n2+S.n1,S.n2+2*S.n1};int ns[4]={S.n2,S.n1,S.n1,S.n2};M*W[4]={&A,&K,&B,&Z};const RM*U[4]={&S.U2,&S.U1,&S.U1,&S.U2};for(int l=0;l<std::min(4,S.n2);l++){R e=0;for(int b=0;b<4;b++)for(int d=0;d<4;d++){C t=0;for(int i=0;i<ns[b];i++)t+=(*W[b])(i,cols[d]+l)*(*U[b])[l*ns[b]+i];e=std::max(e,std::abs(t-(b==d?(R)1:(R)0)));}printf("idx %d dev %.2Le\n",l,(long double)e);}}
  if(cmd=="sum"){ // sum Q lmax nodes threads : C0 and C2 (coefficient of a^2) with l resolved
    R Q=strtold(v[2],0);int lm=atoi(v[3]),nn=atoi(v[4]);R d=std::sqrt(1-Q*Q),rp=1+d,rm=Q*Q/rp,km=d/(rm*rm);std::vector<R>x,wg;gl(nn,x,wg);R rph=(3+std::sqrt(9-8*Q*Q))/2,bc=rph*rph/std::sqrt(rph*rph-2*rph+Q*Q);auto cuts=[&](int l){std::vector<R>q={0};R wt=(l+(R)0.5)/bc,W=7*km;for(R z:{wt-(R)0.35,wt-(R)0.1,wt+(R)0.1,wt+(R)0.4,wt+(R)1,wt+(R)2.2})if(z>q.back()+(R)0.02&&z<W)q.push_back(z);while(q.back()<W){R b=std::min(W,q.back()+std::max((R)1.0*(q.back()-wt),(R)0.3));b=std::min(b,q.back()+(R)1.8*km);if(W-b<(R)0.2*km)b=W;q.push_back(b);}return q;};struct Jb{int l;R w,ww;};std::vector<Jb>jb;for(int l=lm;l>=1;l--){auto cu=cuts(l);for(size_t i=0;i+1<cu.size();i++)for(int j=0;j<nn;j++)jb.push_back({l,(cu[i]+cu[i+1])/2+(cu[i+1]-cu[i])/2*x[j],(cu[i+1]-cu[i])/2*wg[j]});}std::vector<R>e0(lm+1,0),e2(lm+1,0),im(lm+1,0);
    for(int q_=0;q_<(int)jb.size();q_++){int l=jb[q_].l;R w=jb[q_].w,ww=jb[q_].ww;Jet E[2],G,B;for(int m=0;m<2;m++){Sys<Jet>S(0,Q,m,w,l-1,l+1);S.flux(E[m],G,B,l);}R f0=E[0].c[0].real()*(2*l+1),c0=E[0].c[2].real(),c2=E[1].c[2].real()-c0;R f2=(2*l+1)*(c0+c2*l*(l+1)/(R)3);
      {e0[l]+=ww*f0;e2[l]+=ww*f2;im[l]=std::max(im[l],std::fabs(E[1].c[2].imag()));}}
    // C=T/km^2, T=2/(8pi^2 Am) sum; prefactor Am/d^2 *2/(8pi^2)  (Am^{-1} km^{-2}=Am/d^2), jets in a^2: Am=2r_- -Q^2 , r_-=1-sqrt(1-Q^2-a^2)
    R Am0=rm*rm,Am2=1/d;/* d(Am)/d(a^2)=2*dr_-/d(a^2)=1/d */ R f0=Am0/(d*d),f2=Am2/(d*d)+Am0/(d*d*d*d);R S0=0,S2=0;for(int l=1;l<=lm;l++){R a0=e0[l]/(4*PI*PI),a2=e2[l]/(4*PI*PI);S0+=a0*f0;S2+=a2*f0+a0*f2;if(c>6)printf("  l=%d %.10Le %.10Le\n",l,(long double)(a0*f0),(long double)(a2*f0+a0*f2));}
    printf("Q=%.10Lf lmax=%d nn=%d C0=%.12Le C2=%.12Le lastl C0 %.2Le C2 %.2Le\n",(long double)Q,lm,nn,(long double)S0,(long double)S2,(long double)(e0[lm]/(4*PI*PI)*f0),(long double)((e2[lm]*f0+e0[lm]*f2)/(4*PI*PI)));}
  if(cmd=="full"){ // full a Q lextra nodes threads mmax: exact finite-a sphere-averaged C
    R a=strtold(v[2],0),Q=strtold(v[3],0);int lx=atoi(v[4]),nn=atoi(v[5]);int mmx=atoi(v[7]);R d=std::sqrt(1-Q*Q-a*a),rp=1+d,rm=(a*a+Q*Q)/rp,Am=rm*rm+a*a,Ap=rp*rp+a*a,km=d/Am;std::vector<R>x,wg;gl(nn,x,wg);struct J_{int m;R w,ww;int hi;};std::vector<J_>jb;R rph=(3+std::sqrt(9-8*Q*Q))/2,bc=rph*rph/std::sqrt(rph*rph-2*rph+Q*Q);R wc=c>8?atof(v[8]):(R)6;int LM=c>9?atoi(v[9]):999;for(int m=-mmx;m<=mmx;m++){R e1=m*a/Ap,e2=m*a/Am,W=std::max((R)0,e2)+wc*km;std::vector<R>cu={0};if(e1>0)cu.push_back(e1);if(e2>0){cu.push_back(e2);int k=(int)std::ceil((e2-e1)/(2*km));for(int i=1;i<k;i++)cu.push_back(e1+(e2-e1)*i/k);}for(R z:{0.12,0.25,0.4,0.55,0.75,1.0,1.35,1.8,2.5,3.5,5.,7.,10.,14.,20.,28.,40.,56.,80.,110.,150.,200.})if(z<W&&z-cu.back()<1e9)cu.push_back(z);for(int i=1;i<=3;i++)cu.push_back(std::max((R)0,e2)+wc*km*i/3);if(getenv("FINE")){R st=(R)atof(getenv("FINE"))*km;for(R z=st;z<W;z+=st)cu.push_back(z);}std::sort(cu.begin(),cu.end());std::vector<R>cc={0};for(R z:cu)if(z>cc.back()+(R)0.05*std::min((R)1,km))cc.push_back(z);cc.back()=W;for(size_t i=0;i+1<cc.size();i++)for(int j=0;j<nn;j++){R w=(cc[i]+cc[i+1])/2+(cc[i+1]-cc[i])/2*x[j];jb.push_back({m,w,(cc[i+1]-cc[i])/2*wg[j],std::max(std::abs(m)+2,std::min(LM+2,(int)std::ceil(std::max((R)std::abs(m),bc*w))+lx))});}}if(getenv("ADAPT")){R off=atof(getenv("ADAPT"));for(auto&z:jb){int need=std::max(std::max(2,std::abs(z.m)),(int)std::ceil(std::max((R)std::abs(z.m),bc*z.w)+off));R g=std::log10((R)1/(z.w*d));int cap=g>0.7?(int)std::floor((sizeof(R)>8?14:10)/g)-1:99;z.hi=std::max(std::max(3,std::abs(z.m)+1),std::min(std::min(need+1,LM+1),cap));if(getenv("HM"))z.hi=std::min(z.hi,std::max(3,std::abs(z.m)+atoi(getenv("HM"))));}}else if(getenv("HI")){int H=atoi(getenv("HI"));for(auto&z:jb)z.hi=std::max(H,std::abs(z.m)+(H>3?1:0));}std::sort(jb.begin(),jb.end(),[](const J_&p,const J_&q){return p.hi>q.hi;});
    std::vector<R>sm(2*mmx+1,0);
    for(int q=0;q<(int)jb.size();q++){Sys<C>S(a,Q,jb[q].m,jb[q].w,1,jb[q].hi);C E,G,B;S.flux(E,G,B,-1,(!getenv("ADAPT")&&getenv("HI"))?999:std::max(std::abs(jb[q].m),jb[q].hi-(getenv("DROP")?atoi(getenv("DROP")):getenv("ADAPT")?1:2)));
      sm[jb[q].m+mmx]+=E.real()*jb[q].ww;}
    R t=0;for(R z:sm)t+=z;R pf=Am/(d*d)/(4*PI*PI);if(getenv("V"))for(int i=0;i<=2*mmx;i++)printf("m=%d %.8Le\n",i-mmx,(long double)(sm[i]*pf));printf("a=%.8Lf Q=%.8Lf lx=%d mm=%d nn=%d jobs=%d C=%.10Le  edge m %.2Le %.2Le\n",(long double)a,(long double)Q,lx,mmx,nn,(int)jb.size(),(long double)(t*pf),(long double)(sm[0]*pf),(long double)(sm[2*mmx]*pf));}
  return 0;
}
